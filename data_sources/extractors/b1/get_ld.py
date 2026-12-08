import csv
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0,str(Path("work").resolve()))
import fetch_ld

root=Path("work/b1")
fetch_ld.ld=root/"ld"
kind=sys.argv[1]
path={"haas":"haas_hg38.tsv","nafld":"nafld_hg38.tsv"}[kind]
positions=defaultdict(set)
with (root/path).open() as f:
    for row in csv.DictReader(f,delimiter="\t"):
        positions[row["chr"]].add(int(row["pos"]))
by_kind=fetch_ld.ld/kind
by_kind.mkdir(exist_ok=True)
for chrom in positions:
    index=f"chr{chrom}.vcf.gz.tbi"
    ref=Path("work/ld")/index
    if ref.exists() and not (by_kind/index).exists():
        (by_kind/index).symlink_to(ref.resolve())
fetch_ld.ld=by_kind
tasks=[(c,p) for c,p in positions.items() if not (by_kind/f"chr{c}.eur.vcf").exists()]
errors=[]
with ThreadPoolExecutor(max_workers=6) as executor:
    fut={executor.submit(fetch_ld.fetch_chrom,task):task[0] for task in tasks}
    for f in as_completed(fut):
        try:
            f.result()
        except Exception as error:
            errors.append((fut[f],error))
if errors:
    raise SystemExit(str(errors))
print(kind, "reference materialized for",len(positions),"chromosomes",flush=True)
