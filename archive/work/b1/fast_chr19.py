import csv
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0,str(Path("work").resolve()))
import fetch_ld as d

base=Path("work/b1")
normal=d.get_bytes
folder=base/"ld"/"haas_fast"
folder.mkdir(exist_ok=True)
index="chr19.vcf.gz.tbi"
link=folder/index
if not link.exists():
    link.symlink_to((Path("work/ld")/index).resolve())
d.ld=folder
with (base/"haas_hg38.tsv").open() as f:
    positions={int(r["pos"]) for r in csv.DictReader(f,delimiter="\t") if r["chr"]=="19"}
with ThreadPoolExecutor(max_workers=12) as network:
    def fetch(url,lo,hi):
        step=262144
        tasks=[(i,min(i+step,hi)) for i in range(lo,hi,step)]
        return b"".join(network.map(lambda span:normal(url,*span),tasks))
    d.get_bytes=fetch
    d.fetch_chrom(("19",positions))
print(folder/"chr19.eur.vcf",flush=True)
