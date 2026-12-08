#!/usr/bin/env python3
"""Verify the reproduced Figure 2 native slide and Table S7 against the archive."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("figure2", type=Path)
    parser.add_argument("table_s7", type=Path)
    args = parser.parse_args()
    record = json.loads((ROOT / "results/reproduction/verification.json").read_text())
    with ZipFile(args.figure2) as deck:
        for part, expected in record["figure2_archive_sha256"].items():
            if sha256(deck.read(part)).hexdigest() != expected:
                parser.error(f"Archive mismatch for {part}")
    if sha256(args.table_s7.read_bytes()).hexdigest() != record["table_s7_csv_sha256"]:
        parser.error("Archive mismatch for Table S7")
    print("Figure 2 slide and resources and Table S7 CSV match the archived SHA-256 digests.")

if __name__ == "__main__":
    main()
