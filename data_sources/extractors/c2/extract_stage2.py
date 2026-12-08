import csv
import json
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path("work/c2")
sys.path.insert(0,str(Path("work/p3").resolve()))
sys.path.insert(0,str(Path("work").resolve()))
from extract_cis import extract
import fetch_ld


def read(path, encoding="utf-8"):
    with path.open(encoding=encoding) as f:
        return list(csv.DictReader(f))


def coordinates(path, chrom):
    if not path.is_file():
        return set()
    with path.open() as f:
        return {int(line.split("\t",2)[1]) for line in f if line.startswith(f"chr{chrom}\t")}


def make_job(r):
    assay = r["assay"]
    p = Path(r["local_path"])
    assert r["archive_complete"]=="True" and p.stat().st_size==int(r["official_bytes"])
    platform = "UKB_PPP" if r["platform"]=="UKB-PPP" else r["platform"]
    m,x = extract((r["gene"],platform,assay,p),extra_regional_bp=500000)
    m.update(official_md5=r["official_md5"],md5_scope=r["md5_scope"],synapse_id=r["synapse_id"],
             effect_type="marginal" if platform=="deCODE" else "marginal_REGENIE_ADD")
    return m,x


def ld(batch, records):
    positions = defaultdict(set)
    for r in records:
        positions[r["chr"]].add(int(r["pos"]))
    dest = ROOT/"ld"/batch
    dest.mkdir(parents=True,exist_ok=True)
    fetch_ld.ld = dest
    fetch_ld.base = fetch_ld.base.replace("https://","http://",1)
    jobs = []
    for chrom, desired in positions.items():
        name = f"chr{chrom}.eur.vcf"
        cached = [Path("work/ld"), Path("work/p3/ld"), Path("work/p3/p8_ld"), *sorted((ROOT/"ld").iterdir())]
        unresolved = desired-set.union(set(),*(coordinates(d/name,chrom) for d in cached))
        print(chrom,"positions",len(desired),"new",len(unresolved),flush=True)
        if unresolved:
            index = f"chr{chrom}.vcf.gz.tbi"
            if not (dest/index).exists():
                old = Path("work/ld")/index
                if old.is_file():
                    (dest/index).symlink_to(old.resolve())
            jobs.append((chrom,unresolved))
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch_ld.fetch_chrom,jobs))


if __name__=="__main__":
    batch,*genes = sys.argv[1:]
    plan = Path("outputs/阶段2_全部探针与下载状态.csv")
    requested = [r for r in read(plan,"utf-8-sig") if r["gene"] in genes and r["planned_use"]!="仅盘点"]
    assert set(genes)=={r["gene"] for r in requested}
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(make_job,requested))
    variants = [v for _, items in results for v in items]
    assert variants
    with (ROOT/f"{batch}_eligible.csv").open("w",newline="") as f:
        writer = csv.DictWriter(f,list(variants[0]))
        writer.writeheader()
        writer.writerows(variants)
    (ROOT/f"{batch}_extract.json").write_text(json.dumps([m for m,_ in results],indent=2)+"\n")
    ld(batch,variants)
