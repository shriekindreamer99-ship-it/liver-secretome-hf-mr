import csv
import hashlib
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo
import requests

root=Path("work/b1")
block_size=2*1024*1024
config={}
for name,url,md5 in csv.reader((root/"sources.tsv").open(),delimiter="\t"):
    if name.startswith("GCST904"):
        config[name]=(url.replace("https://","http://",1),md5)
name=sys.argv[1]
workers=int(sys.argv[2]) if len(sys.argv)>2 else 12
url,expected=config[name]
dest=root/"inputs"/name
pieces=root/"download_parts"/name
pieces.mkdir(parents=True,exist_ok=True)

def fetch(first,last):
    for attempt in range(5):
        try:
            with requests.get(url,headers={"Range":f"bytes={first}-{last}","Accept-Encoding":"identity"},
                              stream=True,timeout=(12,45)) as r:
                match=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers.get("Content-Range",""))
                if r.status_code!=206 or not match:
                    raise ValueError((r.status_code,r.headers.get("Content-Range")))
                start,end,size=map(int,match.groups())
                if start!=first or end!=min(last,size-1):
                    raise ValueError((first,last,start,end,size))
                data=r.content
                if len(data)!=end-start+1:
                    raise ValueError((len(data),end-start+1))
                return size,data
        except (requests.RequestException,ValueError):
            if attempt==4:
                raise
            time.sleep(1.5*(attempt+1))

total,_=fetch(0,0)
def get_piece(first):
    last=min(total-1,first+block_size-1)
    path=pieces/f"{first:012d}.part"
    if path.exists() and path.stat().st_size==last-first+1:
        return path
    size,data=fetch(first,last)
    assert size==total
    tmp=path.with_suffix(".incoming")
    tmp.write_bytes(data)
    tmp.replace(path)
    return path

ranges=list(range(0,total,block_size))
complete=0
failures=[]
with ThreadPoolExecutor(max_workers=workers) as pool:
    jobs={pool.submit(get_piece,start): start for start in ranges}
    for future in as_completed(jobs):
        try:
            path=future.result()
        except (requests.RequestException, ValueError) as exc:
            failures.append(jobs[future])
            print(name, f"range {jobs[future]} retained as pending: {exc}", flush=True)
            continue
        complete+=path.stat().st_size
        if complete==total or complete%(16*1024*1024)<block_size:
            print(name, f"{complete/1e6:.1f}/{total/1e6:.1f} MB",flush=True)
if failures:
    raise SystemExit(f"{name}: {len(failures)} ranges pending. Verified-length ranges retained.")
staged=dest.with_suffix(dest.suffix+".assembling")
h=hashlib.md5()
with staged.open("wb") as f:
    for start in ranges:
        data=(pieces/f"{start:012d}.part").read_bytes()
        f.write(data)
        h.update(data)
assert staged.stat().st_size==total and h.hexdigest()==expected,(name,h.hexdigest(),expected)
staged.replace(dest)
stamp=datetime.now(ZoneInfo("Asia/Shanghai")).date().isoformat()
(root/"logs"/(name+".download.tsv")).write_text("\t".join((name,stamp,url,expected,str(total)))+"\n")
print(name,"verified MD5",expected,flush=True)
