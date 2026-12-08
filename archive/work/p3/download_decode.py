import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import requests

from collect_p3_inputs import OUTPUT, WORK


DECODE = "https://download.decode.is"
RAW = WORK / "raw"
TRANSFER = WORK / "decode_transfer_v2"
INITIAL = WORK / "decode_transfer_initial"
DELIVERY = OUTPUT / "decode_download_audit.csv"
TZ = ZoneInfo("Asia/Shanghai")
AUDIT_FIELDS = ("gene", "assay", "priority", "official_filename", "size_bytes", "status",
                "bytes_downloaded", "official_md5", "official_md5_scope", "verified_at_beijing", "local_path",
                "release_url", "detail")
ANCHORS = {"HP", "TF", "CP", "HAMP"}
TOKEN = os.environ.get("DECODE_ACCESS_TOKEN", "")
if not TOKEN:
    raise SystemExit("Supply an authorized deCODE access token through DECODE_ACCESS_TOKEN.")
LOCK = threading.Lock()


def authorized_objects():
    files = json.loads((WORK / "decode_authorized_catalog.json").read_text())["files"]
    catalog = {}
    for row in files:
        name = row["Key"]
        match = re.fullmatch(r"([0-9]+_[0-9]+)_[^/]+\.txt\.gz", name)
        if not match:
            continue
        assay = match[1]
        assert assay not in catalog, assay
        catalog[assay] = (name, int(row["Size"]))
    return catalog


def link(session, filename):
    with session.get(f"{DECODE}/s3/fileInfo", params={"token": TOKEN, "file": filename}, timeout=(12, 30)) as reply:
        if reply.status_code != 200:
            raise ValueError(f"deCODE file link HTTP {reply.status_code}")
        data = reply.json()
        return data["url"]


def expected_md5(session, name):
    path = TRANSFER / (name + ".official_md5sum")
    if path.exists():
        text = path.read_text().strip()
    else:
        with session.get(link(session, name.removesuffix("gz") + "md5sum"), timeout=(12, 30)) as reply:
            if reply.status_code != 200:
                raise ValueError(f"official MD5 file HTTP {reply.status_code}")
            text = reply.text.strip()
    match = re.fullmatch(r"([0-9A-Fa-f]{32})\s+\*?(.+)", text)
    if not match:
        raise ValueError("Expected a single published MD5 with an object name")
    checksum_file = Path(match[2]).name
    if checksum_file not in {name, name.removesuffix(".gz")}:
        raise ValueError("Published MD5 refers to an unexpected object")
    if not path.exists():
        path.write_text(text + "\n")
    return match[1].lower(), "uncompressed_txt" if checksum_file != name else "compressed_gzip"


def file_md5(path, scope):
    with (gzip.open(path, "rb") if scope == "uncompressed_txt" else path.open("rb")) as f:
        return hashlib.file_digest(f, "md5").hexdigest()


def transfer_object(session, partial, name, size, progress):
    got = partial.stat().st_size if partial.exists() else 0
    if got > size:
        raise ValueError("Partial file exceeds the published file size")
    if got == size:
        return
    with session.get(link(session, name), headers={"Range": f"bytes={got}-"} if got else {},
                     timeout=(15, 55), stream=True) as reply:
        if got and reply.status_code == 206:
            if reply.headers.get("Content-Range") != f"bytes {got}-{size-1}/{size}":
                raise ValueError("Unexpected resume range")
        elif reply.status_code == 200:
            if int(reply.headers.get("Content-Length", "-1")) != size:
                raise ValueError("Content length differs from the published file size")
            got = 0
        else:
            raise ValueError(f"object download HTTP {reply.status_code}")
        update_at = time.monotonic() + 15
        with partial.open("ab" if got else "wb") as f:
            for chunk in reply.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)
                    got += len(chunk)
                    if time.monotonic() >= update_at:
                        progress(got)
                        update_at = time.monotonic() + 30
    if partial.stat().st_size != size:
        raise ValueError("File size does not match the official listing")


def write_audit(rows):
    stage = TRANSFER / "audit.csv.tmp"
    with stage.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, AUDIT_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    stage.replace(DELIVERY)


def acquire(row, rows):
    name = row["official_filename"]
    size = int(row["size_bytes"])
    destination = RAW / name
    partial = TRANSFER / (name + ".part")
    initial = INITIAL / partial.name
    def progress(count):
        with LOCK:
            row.update(status="downloading", bytes_downloaded=count)
            write_audit(rows)

    if initial.exists() and not partial.exists() and not destination.exists():
        while True:
            state = initial.stat()
            progress(state.st_size)
            if state.st_size == size or time.time() - state.st_mtime > 120:
                initial.replace(partial)
                break
            time.sleep(30)
    else:
        progress(partial.stat().st_size if partial.exists() else 0)
    problem = ""
    with requests.Session() as session:
        for attempt in range(4):
            try:
                md5, scope = expected_md5(session, name)
                if destination.exists():
                    if destination.stat().st_size != size or file_md5(destination, scope) != md5:
                        raise ValueError("An existing destination file differs from the published file")
                else:
                    transfer_object(session, partial, name, size, progress)
                    if file_md5(partial, scope) != md5:
                        partial.replace(partial.with_suffix(f".md5_mismatch_{int(time.time())}"))
                        raise ValueError("MD5 mismatch. The failed file is quarantined")
                    partial.replace(destination)
                with LOCK:
                    row.update(status="verified", bytes_downloaded=size, official_md5=md5, official_md5_scope=scope,
                               verified_at_beijing=datetime.now(TZ).strftime("%Y-%m-%d %H:%M:%S"),
                               local_path=str(destination.resolve()), detail="")
                    write_audit(rows)
                print(f"VERIFIED {row['gene']} {row['assay']} {size:,} bytes", flush=True)
                return True
            except requests.RequestException as e:
                problem = type(e).__name__
            except (ValueError, KeyError, gzip.BadGzipFile, EOFError) as e:
                problem = str(e) if not isinstance(e, json.JSONDecodeError) else "Invalid JSON response"
            time.sleep(1.5 * (attempt + 1))
    with LOCK:
        row.update(status="pending_retry", detail=problem)
        write_audit(rows)
    print(f"PENDING {row['gene']} {row['assay']} {problem}", flush=True)
    return False


def load_jobs(catalog):
    with (OUTPUT / "P3_人工下载清单.csv").open(encoding="utf-8-sig") as f:
        need = [r for r in csv.DictReader(f) if r["platform"] == "deCODE"]
    rows = []
    for r in need:
        name, size = catalog[r["assay"]]
        priority = "P8" if r["priority"].startswith("1_") else "P7" if r["gene"] in ANCHORS else "P3"
        rows.append(dict(gene=r["gene"], assay=r["assay"], priority=priority, official_filename=name,
                         size_bytes=size, status="queued", bytes_downloaded=0, official_md5="", official_md5_scope="",
                         verified_at_beijing="", local_path="",
                         release_url="https://www.decode.com/summarydata/", detail=""))
    return rows


if __name__ == "__main__":
    if (WORK / "P3_BULK_PAUSED").exists():
        raise SystemExit("The user paused bulk P3 acquisition before C1 stage 1.")
    options = argparse.ArgumentParser()
    options.add_argument("--workers", type=int, default=5)
    options.add_argument("--priority", nargs="+", choices=["P8", "P7", "P3"], default=["P8", "P7", "P3"])
    args = options.parse_args()
    RAW.mkdir(exist_ok=True)
    TRANSFER.mkdir(exist_ok=True)
    rows = load_jobs(authorized_objects())
    prev = {}
    if DELIVERY.exists():
        with DELIVERY.open() as f:
            prev = {r["assay"]: r for r in csv.DictReader(f)}
    for r in rows:
        if r["assay"] not in prev:
            continue
        known = prev[r["assay"]]
        path = RAW / r["official_filename"]
        if known["status"] == "verified" and known.get("official_md5_scope") and path.is_file() and path.stat().st_size == r["size_bytes"]:
            r.update(known, size_bytes=int(known["size_bytes"]))
    write_audit(rows)
    print(f"Matched {len(rows)} files; {sum(r['size_bytes'] for r in rows)/1e9:.2f} GB", flush=True)
    failures = []
    for tier in args.priority:
        group = [r for r in rows if r["priority"] == tier and r["status"] != "verified"]
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            jobs = {pool.submit(acquire, r, rows): r for r in group}
            for future in as_completed(jobs):
                if not future.result():
                    failures.append(jobs[future]["assay"])
    print(f"{sum(r['status']=='verified' for r in rows)} of {len(rows)} files verified", flush=True)
    if failures:
        raise SystemExit(1)
