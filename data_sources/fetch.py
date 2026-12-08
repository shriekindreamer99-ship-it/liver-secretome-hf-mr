#!/usr/bin/env python3
"""Download or verify one authorized provider file outside the release repository."""
from argparse import ArgumentParser
import csv
import gzip
import hashlib
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
import shutil

REGISTRY = Path(__file__).with_name("datasets.csv")
REPO = REGISTRY.parents[1]

def digest(path, algorithm, scope):
    opener = gzip.open if scope == "decompressed text" else open
    with opener(path, "rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--verify", type=Path, help="verify a file already obtained from the provider")
    parser.add_argument("--authorized", action="store_true", help="confirm provider access terms were satisfied")
    args = parser.parse_args()
    with REGISTRY.open(newline="",encoding="utf-8") as stream:
        datasets = {r["id"]: r for r in csv.DictReader(stream)}
    record = datasets.get(args.dataset)
    if not record:
        parser.error("Unknown dataset ID. See data_sources/datasets.csv.")
    checksum = record["expected_checksum"]
    destination = args.directory.resolve()
    if args.verify:
        path = args.verify.resolve()
    else:
        if not args.authorized:
            parser.error("Use --authorized after reviewing the provider access terms.")
        if destination == REPO or REPO in destination.parents:
            parser.error("Choose a destination outside the release repository.")
        if not record["download_url"] or "inner gzip" == record["checksum_scope"]:
            parser.error(f"Obtain this file from the provider first: {record['landing_page']}")
        filename = record["filename"]
        destination.mkdir(parents=True, exist_ok=True)
        path = destination / filename
        if not path.exists():
            with NamedTemporaryFile(dir=destination, prefix=f".{filename}.", delete=False) as buffer:
                staged = Path(buffer.name)
            try:
                with urlopen(record["download_url"], timeout=120) as response, staged.open("wb") as buffer:
                    shutil.copyfileobj(response, buffer, 1024 * 1024)
                if checksum and digest(staged, record["checksum_type"], record["checksum_scope"]) != checksum:
                    raise SystemExit("Provider file checksum mismatch.")
                staged.replace(path)
            finally:
                staged.unlink(missing_ok=True)
    if checksum:
        found = digest(path, record["checksum_type"], record["checksum_scope"])
        if found != checksum:
            raise SystemExit("Checksum mismatch.")
        print(record["checksum_type"], found, path.name)
    else:
        print("Local SHA-256 (no historical whole-file digest recorded)", digest(path,"sha256",""), path.name)

if __name__ == "__main__":
    main()
