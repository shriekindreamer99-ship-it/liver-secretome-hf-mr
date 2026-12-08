"""Download and verify only the registered Broadaway Zenodo v2 marginal archive."""
import hashlib
import json
import random
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path

import requests

ROOT=Path('work/postfreeze_estimates')
NAME='Liver_eQTL_Meta_Marginal_20240530.tar.gz'
SIZE=1965696758
MD5='f1fb76a91fe351fa965fd6859c2d291f'
CHUNK=16*(1<<20)
ORIGINS=[f'https://zenodo.org/api/records/20433104/files/{NAME}/content',
         f'https://zenodo.org/records/20433104/files/{NAME}?download=1']


def fetch(start):
    stop=min(SIZE,start+CHUNK)
    cache=ROOT/'ranges'/f'{start}-{stop}.part'
    if cache.is_file() and cache.stat().st_size==stop-start:
        return cache
    transient=cache.with_suffix('.incoming')
    error=''
    for attempt in range(8):
        url=ORIGINS[(attempt+start//CHUNK)%len(ORIGINS)]
        try:
            headers={'Range':f'bytes={start}-{stop-1}','Accept-Encoding':'identity'}
            with requests.get(url,headers=headers,stream=True,timeout=(12,45)) as response:
                region=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',response.headers.get('Content-Range',''))
                if response.status_code!=206 or not region or tuple(map(int,region.groups()))!=(start,stop-1,SIZE):
                    raise IOError(f'HTTP {response.status_code} unexpected Content-Range {response.headers.get("Content-Range")}')
                with transient.open('wb') as stream:
                    for part in response.iter_content(1<<20):stream.write(part)
                    if stream.tell()!=stop-start:raise IOError('short HTTP range')
            transient.replace(cache)
            return cache
        except (OSError,requests.RequestException) as exc:
            error=str(exc)
            time.sleep(min(20,1.5*(attempt+1))+random.random())
    raise OSError(f'{start}-{stop} {error}')


def combine(parts):
    partial=ROOT/(NAME+'.incoming')
    md5=hashlib.md5(); sha=hashlib.sha256()
    with partial.open('wb') as output:
        for part in parts:
            with part.open('rb') as source:
                while payload:=source.read(1<<22):
                    md5.update(payload);sha.update(payload);output.write(payload)
        assert output.tell()==SIZE,output.tell()
    assert md5.hexdigest()==MD5,md5.hexdigest()
    target=ROOT/NAME
    partial.replace(target)
    for part in parts:part.unlink()
    metadata=dict(dataset='Zenodo 20433104 v2', file=NAME, size=SIZE,md5=MD5,sha256=sha.hexdigest(),
                  download_date='2026-12-03',origins=ORIGINS)
    (ROOT/'marginal_download.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print(metadata,flush=True)


if __name__=='__main__':
    folder=ROOT/'ranges';folder.mkdir(exist_ok=True)
    starts=list(range(0,SIZE,CHUNK)); failures={}; output={}
    with ThreadPoolExecutor(max_workers=16) as pool:
        jobs={pool.submit(fetch,k):k for k in starts}
        for future in as_completed(jobs):
            k=jobs[future]
            try:output[k]=future.result()
            except Exception as exc:failures[k]=str(exc); print('ERROR',k,str(exc),flush=True)
            if len(output)%5==0:print('verified ranges',len(output),'of',len(starts),flush=True)
    if failures:
        (ROOT/'marginal_transfer_errors.json').write_text(json.dumps(failures,indent=2)+'\n')
        sys.exit(1)
    combine([output[k] for k in starts])
