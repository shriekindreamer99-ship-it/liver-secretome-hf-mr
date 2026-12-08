import csv
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0,str(Path("work").resolve()))
import fetch_ld as d

root=Path("work/b1")
folder=root/"ld"/"nafld_fast"
folder.mkdir(exist_ok=True)
d.ld=folder
normal=d.get_bytes

def positions(file):
    out=defaultdict(set)
    with file.open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            out[row["chr"]].add(int(row["pos"]))
    return out

prev=positions(root/"haas_hg38.tsv")
new=positions(root/"nafld_hg38.tsv")
with ThreadPoolExecutor(max_workers=10) as network:
    def splits(url,lo,hi):
        size=262144
        ranges=[(i,min(i+size,hi)) for i in range(lo,hi,size)]
        return b"".join(network.map(lambda p:normal(url,*p),ranges))
    d.get_bytes=splits
    def step(c,need):
        target=root/"ld"/"nafld"/f"chr{c}.eur.vcf"
        if target.exists():
            return
        source=root/"ld"/"haas"/f"chr{c}.eur.vcf"
        need_fetch=need-prev[c] if source.exists() else need
        existing_index=Path("work/ld")/f"chr{c}.vcf.gz.tbi"
        index=folder/existing_index.name
        if existing_index.exists() and not index.exists():
            index.symlink_to(existing_index.resolve())
        data=[]
        if source.exists():
            data.append(source.read_bytes().splitlines())
        delta=folder/f"chr{c}.eur.vcf"
        if need_fetch:
            if not delta.exists():
                d.fetch_chrom((c,need_fetch))
            data.append(delta.read_bytes().splitlines())
        headers={block[0] for block in data}
        assert len(headers)==1
        selected={row for block in data for row in block[1:] if int(row.split(b"\t",2)[1]) in need}
        tmp=target.with_suffix(".merged")
        tmp.write_bytes(b"\n".join([next(iter(headers)),*sorted(selected,key=lambda row:int(row.split(b"\t",2)[1]))])+b"\n")
        tmp.replace(target)
        print("NAFLD",c,len(need),len(need_fetch),len(selected),flush=True)
    with ThreadPoolExecutor(max_workers=5) as workers:
        for f in as_completed(workers.submit(step,chr,need) for chr,need in new.items()):
            f.result()
