import csv
import gzip
import struct
import subprocess
import sys
import re
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0,str(Path("work").resolve()))
from fetch_ld import bgzf_text, merge

root=Path("work/b1")
stem="GCST90797578.h.tsv.gz"
url="http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90797001-GCST90798000/GCST90797578/harmonised/"+stem

def get_bytes(url, lo, hi):
    cache=root/"lv_ranges"
    cache.mkdir(exist_ok=True)
    dest=cache/f"{lo}-{hi}.bgzf"
    if dest.exists():
        return dest.read_bytes()
    local=root/"aspera"/"inputs"/stem
    if local.with_suffix(local.suffix + ".md5.ok").exists() and local.stat().st_size>hi:
        with local.open("rb") as fh:
            fh.seek(lo)
            return fh.read(hi-lo)
    origins=(url,url.replace("ftp.ebi.ac.uk","hl-xfer-public.ebi.ac.uk"))
    with tempfile.TemporaryDirectory(dir=cache) as folder:
        h=Path(folder)/"headers"
        part=Path(folder)/"part"
        for host in origins*2:
            r=subprocess.run(["curl","-fsSL","--connect-timeout","12","--max-time","25",
                               "--range",f"{lo}-{hi-1}","-D",str(h),"-o",str(part),host],capture_output=True)
            if r.returncode!=0 or not h.exists():
                continue
            match=re.search(r"^Content-Range: bytes (\d+)-(\d+)/(\d+)",h.read_text(),re.I|re.M)
            if match and int(match[1])==lo and int(match[2])==min(hi,int(match[3]))-1:
                data=part.read_bytes()
                if len(data)==int(match[2])-lo+1:
                    part.replace(dest)
                    return data
        raise IOError(f"Unable to verify range {lo}-{hi} for official GCST90797578")

def query_chunks(index, positions):
    data=gzip.decompress(index)
    assert data[:4]==b"TBI\x01"
    n_ref, fmt, seq_col, beg_col, end_col, meta, skip, name_len=struct.unpack_from("<8i",data,4)
    names=data[36:36+name_len].rstrip(b"\0").decode().split("\0")
    assert len(names)==n_ref, (len(names),n_ref)
    ptr=36+name_len
    target_chroms=set()
    spans=[]
    for name in names:
        normalized=name.removeprefix("chr")
        if normalized in positions:
            target_chroms.add(normalized)
        target_bins={4681+((p-1)>>14) for p in positions.get(normalized,[])}
        bins=struct.unpack_from("<i",data,ptr)[0]
        ptr+=4
        for _ in range(bins):
            b,n=struct.unpack_from("<2I",data,ptr)
            ptr+=8
            if b in target_bins:
                for j in range(n):
                    start,end=struct.unpack_from("<QQ",data,ptr+16*j)
                    spans.append((start>>16,(end>>16)+65536))
            ptr+=n*16
        linear=struct.unpack_from("<i",data,ptr)[0]
        ptr+=4+linear*8
    print("index columns",seq_col,beg_col,end_col,"format",fmt,"contigs lacking index",sorted(set(positions)-target_chroms))
    return merge(spans),seq_col-1,beg_col-1

positions=defaultdict(set)
studies=sys.argv[1:] or ["haas","nafld"]
for study in studies:
    with (root/(study+"_leads.tsv")).open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            positions[r["chr"]].add(int(r["pos"]))
index=(root/"inputs"/(stem+".tbi")).read_bytes()
spans,name_i,pos_i=query_chunks(index,positions)
head=bgzf_text(get_bytes(url,0,65536)).split(b"\n",1)[0].decode().rstrip("\r")
header=head.split("\t")
print(header,flush=True)
assert header[name_i].lstrip("#") in {"hm_chrom","chromosome","hm_chromosome","chrom"} and header[pos_i] in {"hm_pos","base_pair_location","position"},(header,name_i,pos_i)
targets={(k.encode(),str(p).encode()) for k,ps in positions.items() for p in ps}
def find(rng):
    hits=set()
    for row in bgzf_text(get_bytes(url,*rng)).split(b"\n"):
        fields=row.split(b"\t")
        if len(fields)!=len(header):
            continue
        if (fields[name_i].removeprefix(b"chr"),fields[pos_i]) in targets:
            hits.add(row)
    return hits
with ThreadPoolExecutor(max_workers=4) as ex:
    variants=set().union(*ex.map(find,spans))
out=root/("lvm_hits_"+("_".join(studies))+".tsv")
with out.open("wb") as f:
    f.write(head.encode()+b"\n")
    for row in sorted(variants):
        f.write(row+b"\n")
print("LV mass hits",len(variants),"positions queried",len(targets),flush=True)
