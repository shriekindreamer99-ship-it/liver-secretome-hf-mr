"""Resume the Broadaway v2 isolated archive using independent verified byte ranges."""
import hashlib
import json
import random
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

ROOT=Path('work/final_two')
FOLDER=ROOT/'isolated_ranges'
FILE='Liver_eQTL_Meta_Isolated_20240530.tar.gz'
SIZE=637_903_547
MD5='e9d3ae1a777c5a68f69171d60483c6a9'
CHUNK=8*(1<<20)
GET=4*(1<<20)
URLS=[f'https://zenodo.org/api/records/20433104/files/{FILE}/content',
      f'https://zenodo.org/records/20433104/files/{FILE}?download=1']


def fetch(start):
    finish=min(SIZE,start+CHUNK)
    path=FOLDER/f'{start}-{finish}.part'
    failures=0
    while True:
        received=path.stat().st_size if path.exists() else 0
        if received==finish-start:
            return path
        assert received<finish-start
        first=start+received; last=min(first+GET,finish)-1
        url=URLS[(start//CHUNK+failures)%len(URLS)]
        try:
            with requests.get(url,headers={'Range':f'bytes={first}-{last}','Accept-Encoding':'identity'},timeout=(12,38),stream=True) as r:
                match=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers.get('Content-Range',''))
                if r.status_code!=206 or not match or tuple(map(int,match.groups()))!=(first,last,SIZE):
                    raise OSError(f'Unexpected HTTP {r.status_code} content range {r.headers.get("Content-Range")}')
                with path.open('ab') as f:
                    for piece in r.iter_content(1<<16):
                        f.write(piece)
                    if f.tell()!=last-start+1:
                        raise OSError('Incomplete response')
            failures=0
        except (requests.RequestException,OSError) as exc:
            failures=0 if path.exists() and path.stat().st_size>received else failures+1
            if failures>=20:
                raise OSError(f'Unresolved isolated archive range at {first}') from exc
            if failures in (4,8,12):
                print(first,'waiting for server',str(exc)[:120],flush=True)
            time.sleep(min(20,1.6*failures)+random.random())


def main():
    FOLDER.mkdir(exist_ok=True)
    dest=ROOT/FILE; working=dest.with_suffix('.assembling')
    if dest.exists():
        with dest.open('rb') as f:
            assert dest.stat().st_size==SIZE and hashlib.file_digest(f,'md5').hexdigest()==MD5
        return
    starts=list(range(0,SIZE,CHUNK)); parts={}
    with ThreadPoolExecutor(max_workers=24) as pool:
        tasks={pool.submit(fetch,s):s for s in starts}
        for future in as_completed(tasks):
            parts[tasks[future]]=future.result()
            if len(parts)%8==0:
                print(f'Isolated archive complete ranges {len(parts)} / {len(starts)}',flush=True)
    md5=hashlib.md5();sha=hashlib.sha256()
    with working.open('wb') as out:
        for s in starts:
            with parts[s].open('rb') as f:
                while buf:=f.read(1<<22):
                    md5.update(buf);sha.update(buf);out.write(buf)
        assert out.tell()==SIZE and md5.hexdigest()==MD5,(out.tell(),md5.hexdigest())
    working.replace(dest)
    meta=dict(file=FILE,size=SIZE,published_md5=MD5,verified_md5=md5.hexdigest(),sha256=sha.hexdigest(),
              release='Zenodo 20433104 v2',origins=URLS,retrieved='2026-12-04')
    (ROOT/'isolated_download.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(meta,flush=True)


if __name__=='__main__':main()
