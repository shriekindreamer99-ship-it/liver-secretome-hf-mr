import csv
import argparse
import gzip
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import requests

from collect_p3_inputs import OUTPUT, P8, SOURCES, WORK
from extract_cis import extract


def stage_local(source):
    gene, platform, assay, path = source
    file = path.stat()
    fingerprint = [file.st_size, file.st_mtime_ns, file.st_ino]
    receipt = WORK / "p8_intake_checkpoints" / f'{platform}__{assay.replace(":", "_")}.json'
    if receipt.exists():
        checked = json.loads(receipt.read_text())
        if checked["fingerprint"] == fingerprint and Path(checked["extract"][0]["raw_path"]).is_file():
            return checked["receipt"], checked["extract"]
    if platform == "deCODE":
        official = CATALOG[path.name]
        assert path.stat().st_size == official["Size"], (assay, path.stat().st_size, official["Size"])
        sidecar = path.with_suffix(".md5sum")
        tokens = sidecar.read_text().strip().split(maxsplit=1)
        assert len(tokens) == 2
        expected, filename = tokens
        assert Path(filename.lstrip("*")).name == path.name.removesuffix(".gz")
        with gzip.open(path, "rb") as stream:
            md5 = hashlib.file_digest(stream, "md5").hexdigest()
        assert md5 == expected.lower(), (gene, assay, md5)
        scope = "uncompressed_txt"
        url = "https://www.decode.com/summarydata/"
        entity = ""
        state = "verified"
    else:
        with path.open("rb") as stream:
            md5 = hashlib.file_digest(stream, "md5").hexdigest()
        registration = UKB_RELEASE[assay]
        assert registration["archive_name_or_pattern"].casefold() == path.name.casefold()
        entity = registration["official_url"].rsplit(":", 1)[-1]
        scope = "original_tar"
        url = registration["official_url"]
        state = "official_md5_pending"
    print(state, gene, platform, assay, flush=True)
    record = dict(gene=gene, platform=platform, assay=assay, filename=path.name,
                  size_bytes=path.stat().st_size, official_release_url=url, official_synapse_id=entity,
                  computed_md5=md5, verified_md5=md5 if state == "verified" else "",
                  verification_status=state, checksum_object=scope, local_source=str(path.resolve()))
    result = extract(source)
    receipt.write_text(json.dumps({"fingerprint": fingerprint, "receipt": record, "extract": result}) + "\n")
    return record, result


def match_synapse(record):
    md5 = record["computed_md5"]
    response = requests.get("https://repo-prod.prod.sagebase.org/repo/v1/entity/md5/" + md5, timeout=(7, 15))
    response.raise_for_status()
    hits = [r for r in response.json()["results"] if r["name"].casefold() == record["filename"].casefold()
            and record["official_synapse_id"] == r["id"]]
    assert len(hits) == 1, (record["gene"], record["assay"], "no Synapse name and digest match")
    record.update(verified_md5=md5, verification_status="verified")


CATALOG = {r["Key"]: r for r in json.loads((WORK / "decode_authorized_catalog.json").read_text())["files"]}
with (OUTPUT / "P3_人工下载清单.csv").open(encoding="utf-8-sig") as stream:
    UKB_RELEASE = {r["assay"]: r for r in csv.DictReader(stream) if r["platform"] == "UKB-PPP"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-online", action="store_true")
    args = parser.parse_args()
    batch = [r for r in SOURCES if r[0] in P8]
    assert len(batch) == 15 and {r[0] for r in batch} == P8
    (WORK / "p8_intake_checkpoints").mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        items = list(pool.map(stage_local, batch))
    receipts = [a for a, _ in items]
    audits = [a for _, (a, _) in items]
    eligible = [r for _, (_, variants) in items for r in variants]
    if args.verify_online:
        for r in receipts:
            if r["platform"] == "UKB_PPP":
                match_synapse(r)
    for out, rows in [(OUTPUT / "p8_archive_verification.csv", receipts), (WORK / "p8_eligible.csv", eligible)]:
        if not rows:
            continue
        with out.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    (WORK / "p8_extract_audit.json").write_text(json.dumps(audits, indent=2) + "\n")
