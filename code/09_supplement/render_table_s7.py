#!/usr/bin/env python3
"""Format Table S7 from frozen group counts, without reclassification."""
from argparse import ArgumentParser
import csv
from itertools import groupby
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
COUNTS = ROOT / "results/frozen/observational_comparison/category_counts.csv"
HEADER = [
    "Observational model", "Rule", "Paired n", "Associated n", "A (A′)",
    "B", "C (C+)", "Strict unresolved", "Below threshold", "D",
]
MODELS = {
    "fixed": "Fixed-effect meta-analysis",
    "hunt3": "HUNT 3",
    "aric_v3": "ARIC visit 3",
    "aric_v5": "ARIC visit 5",
    "random": "Random-effects meta-analysis",
}

def rows(source):
    with source.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        for (model, rule), group in groupby(reader, lambda row: (row["observation_model"], row["classification"])):
            block = list(group)
            counts = {row["category"]: row["count"] for row in block}
            paired = block[0]["paired_denominator"]
            associated = block[0]["observationally_associated_denominator"]
            yield [MODELS[model], {"main": "Primary", "strict_A": "Strict"}[rule], paired, associated,
                   f"{counts['A']} ({counts['A_prime_subset']})", counts["B"],
                   f"{counts['C']} ({counts['C_plus_subset']})", counts.get("strict_A_threshold_unmet", "0"),
                   counts["observation_threshold_unmet"], counts["D"]]

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--counts", type=Path, default=COUNTS)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows(args.counts))

if __name__ == "__main__":
    main()
