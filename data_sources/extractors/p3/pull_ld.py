import csv
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from collect_p3_inputs import WORK

sys.path.insert(0, str(Path("work").resolve()))
import fetch_ld

positions = defaultdict(set)
with (WORK / "eligible.csv").open() as stream:
    for row in csv.DictReader(stream):
        positions[row["chr"]].add(int(row["pos"]))

fetch_ld.ld = WORK / "ld"
fetch_ld.ld.mkdir(exist_ok=True)
tasks = []
for chrom, target in positions.items():
    index = f"chr{chrom}.vcf.gz.tbi"
    stage_a = Path("work/ld") / f"chr{chrom}.eur.vcf"
    with stage_a.open() as source:
        cached = {int(row.split("\t", 2)[1]) for row in source if row.startswith(f"chr{chrom}\t")}
    missing = target - cached
    if missing and not (fetch_ld.ld / f"chr{chrom}.eur.vcf").exists():
        stage_a_index = stage_a.parent / index
        if stage_a_index.exists() and not (fetch_ld.ld / index).exists():
            (fetch_ld.ld / index).symlink_to(stage_a_index.resolve())
        tasks.append((chrom, missing))
with ThreadPoolExecutor(max_workers=2) as pool:
    list(pool.map(fetch_ld.fetch_chrom, tasks))
(WORK / "ld_fetch_complete").write_text("Coordinate retrieval complete for " + ", ".join(sorted(positions)) + "\n")
