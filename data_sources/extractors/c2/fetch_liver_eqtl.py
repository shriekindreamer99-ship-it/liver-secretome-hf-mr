import csv
import gzip
import hashlib
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

ROOT = Path("work/c2")
sys.path.insert(0, str(Path("work/c1").resolve()))
from get_remote_outcome import bgzf_text, chrom_name, get_range, indexed_regions, merge_nearby

CACHE = ROOT/"cache"/"gtex_liver"
PATH = "/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Liver.tsv.gz"
URLS = [f"{scheme}://{host}{PATH}" for scheme in ("http","https")
        for host in ("ftp.ebi.ac.uk","hl-xfer-public.ebi.ac.uk")]
INDEX_SIZE = 2_193_890


def index_part(first):
    last = min(first+262_144,INDEX_SIZE)-1
    for attempt in range(4):
        try:
            url = URLS[attempt % len(URLS)] + ".tbi"
            with requests.get(url,headers={"Range":f"bytes={first}-{last}"},timeout=(6,9)) as r:
                if (r.status_code==206 and r.headers.get("Content-Range")==f"bytes {first}-{last}/{INDEX_SIZE}" and
                        len(r.content)==last-first+1):
                    return r.content
        except requests.RequestException:
            time.sleep(0.25*(attempt+1))
    raise OSError(f"Could not verify eQTL index bytes {first}-{last}")


def region_rows(gene, interval, index, header):
    chrom, ensembl, start, end = interval
    points = set(range(((start-1)//16384)*16384+1,end,16384)) | {start,end}
    spans, c, p, coverage = indexed_regions(index,{chrom:points})
    assert header[c] == "chromosome" and header[p] == "position"
    compressed_start, compressed_end = spans[0][0], max(hi for _,hi in spans)
    print(gene, "compressed source range", compressed_start, compressed_end, flush=True)
    def read_span(span):
        block = bgzf_text(get_range(URLS,CACHE,*span))
        observed, rows = [], set()
        for line in block.splitlines():
            cells = line.split(b"\t")
            if len(cells)!=len(header) or not cells[p].isdigit() or chrom_name(cells[c].decode())!=chrom:
                continue
            pos = int(cells[p])
            observed.append(pos)
            if start<=pos<=end and cells[header.index("gene_id")].decode().split(".")[0]==ensembl:
                rows.add((pos,line))
        return observed, rows

    full = CACHE/f"{compressed_start}-{compressed_end}.bgzf"
    read_spans = [(compressed_start,compressed_end)] if full.exists() else merge_nearby(spans)
    with ThreadPoolExecutor(max_workers=3) as pool:
        pieces = list(pool.map(read_span,read_spans))
    observed = [position for p, _ in pieces for position in p]
    distinct = sorted(set().union(*(rows for _, rows in pieces)))
    rows = [dict(zip(header,line.decode().split("\t"),strict=True)) for _,line in distinct]
    assert min(observed)<=start and max(observed)>=end
    audit = {"source": URLS[0], "index_sha256":hashlib.sha256(index).hexdigest(),
             "interval":[start,end], "bounding_observed":[min(observed),max(observed)],"rows":len(rows)}
    print(gene,audit,flush=True)
    with (ROOT/f"{gene.lower()}_gtex_liver.tsv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,header,delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    (ROOT/f"{gene.lower()}_gtex_liver.json").write_text(json.dumps(audit,indent=2)+"\n")


def candidate_centers(gene):
    path = ROOT/f"{gene.lower()}_leads.csv"
    if path.is_file():
        with path.open() as f:
            return [int(r["pos"]) for r in csv.DictReader(f)]
    for eligible in sorted(ROOT.glob("batch*_eligible.csv")):
        with eligible.open() as f:
            rows = [r for r in csv.DictReader(f) if r["gene"]==gene]
        if rows:
            groups = {r["platform"] for r in rows}
            with Path("outputs/阶段2_全部探针与下载状态.csv").open(encoding="utf-8-sig") as inp:
                assays = [r for r in csv.DictReader(inp) if r["gene"]==gene and r["planned_use"]!="仅盘点"]
            if len(groups)!=len(assays):
                return []
            def strength(r):
                p = float(r["mlp"])
                return (p,float(r["f"]) if math.isinf(p) else 0,-int(r["pos"]))
            return [int(max((r for r in rows if r["platform"]==p),key=strength)["pos"]) for p in groups]
    return []


if __name__=="__main__":
    CACHE.mkdir(exist_ok=True)
    header = bgzf_text(get_range(URLS,CACHE,0,65536)).splitlines()[0].decode().split("\t")
    header[0] = header[0].lstrip("#")
    print(header,flush=True)
    index_file = CACHE/"Liver.tsv.gz.tbi"
    if not index_file.exists():
        with ThreadPoolExecutor(max_workers=3) as pool:
            index = b"".join(pool.map(index_part,range(0,INDEX_SIZE,262_144)))
        assert len(index)==INDEX_SIZE and gzip.decompress(index).startswith(b"TBI\x01")
        index_file.write_bytes(index)
    index = index_file.read_bytes()
    with Path("outputs/list_locked.csv").open() as f:
        regions = {r["gene"]:r for r in csv.DictReader(f)}
    for gene in sys.argv[1:]:
        g = regions[gene]
        centers = candidate_centers(gene)
        if centers:
            lo,hi = min(centers)-500000,max(centers)+500000
        else:
            lo,hi = int(g["gene_start_hg38"])-1500000,int(g["gene_end_hg38"])+1500000
        path = ROOT/f"{gene.lower()}_gtex_liver.json"
        if path.is_file() and (ROOT/f"{gene.lower()}_gtex_liver.tsv").is_file():
            old_lo,old_hi = json.loads(path.read_text())["interval"]
            if old_lo<=lo and hi<=old_hi:
                continue
        region_rows(gene,(g["chr_hg38"],g["ensembl_id"],max(1,lo),hi),index,header)
