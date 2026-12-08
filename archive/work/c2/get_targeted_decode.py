import argparse
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import requests

sys.path.insert(0, str(Path("work/p3").resolve()))
import download_decode as decode

root = Path("work/c2")
decode.TRANSFER = root / "targeted_transfer"
jobs = {"ITIH3": "7145_1", "ITIH1": "7955_195", "AGT": "3484_60", "HP": "3054_3"}


def download(gene_assay):
    gene, assay = gene_assay
    name, size = catalog[assay]
    final = Path("work/p3/raw") / name
    staged = decode.TRANSFER / (name+".part")
    with requests.Session() as session:
        md5, scope = decode.expected_md5(session, name)
        if final.exists():
            assert final.stat().st_size == size and decode.file_md5(final, scope) == md5
        else:
            url = decode.link(session, name)
            command = ["curl", "--fail", "--silent", "--show-error", "--http2", "--location",
                       "--connect-timeout", "12", "--max-time", str(options.max_time), "--output", str(staged), "--config", "-"]
            proc = subprocess.run(command, input=f'url = "{url}"\n', text=True, capture_output=True)
            have = staged.stat().st_size if staged.exists() else 0
            print(gene, "official transfer exit",proc.returncode,"bytes",have,"of",size,flush=True)
            if proc.returncode or have != size:
                return gene, {"status": "incomplete_official_transfer", "assay": assay, "file": name,
                              "bytes_acquired": have, "expected_bytes": size, "curl_exit": proc.returncode}
            assert decode.file_md5(staged, scope) == md5
            staged.replace(final)
    print(gene, "MD5 verified", flush=True)
    return gene, {"status": "official_full_archive_verified", "assay": assay, "file": name, "expected_bytes": size,
                  "official_md5": md5, "checksum_object": scope, "verified_at":datetime.now(ZoneInfo("Asia/Shanghai")).isoformat()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--full-retry", action="store_true")
    options = parser.parse_args()
    options.max_time = 7200 if options.full_retry else 660
    stem = "decode_targeted_status"
    if options.full_retry:
        decode.TRANSFER = root / "targeted_full_retry"
        jobs.pop("AGT")
        stem = "decode_targeted_full_retry_status"
    decode.TRANSFER.mkdir(exist_ok=True)
    catalog = decode.authorized_objects()
    print("Targeted official deCODE transfer", ", ".join(jobs), flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = dict(pool.map(download, jobs.items()))
    (root / f"{stem}.json").write_text(json.dumps(results,indent=2)+"\n")
