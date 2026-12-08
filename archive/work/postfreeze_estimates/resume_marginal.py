"""Recover stalled range transfers without discarding already-received bytes."""
import hashlib
import json
import os
import random
import re
import time
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path

import requests

from fetch_marginal import ROOT,NAME,SIZE,MD5,CHUNK,ORIGINS

META=ROOT/'marginal_download.json'
CAP=3*(1<<20)


def target(start):
    stop=min(SIZE,start+CHUNK)
    return stop, ROOT/'ranges'/f'{start}-{stop}'


def is_ready(path, width):
    try:return path.stat().st_size==width
    except FileNotFoundError:return False


def salvage(base, scratch):
    loc=scratch.stat().st_size if scratch.exists() else 0
    if loc:
        mode='ab'
    else:
        mode='wb'
    for origin in (base.with_suffix('.incoming'), base.with_suffix('.assist')):
        try:
            actual=origin.stat().st_size
            if actual<=loc:continue
            with origin.open('rb') as stream:
                stream.seek(loc); tail=stream.read(actual-loc)
            if not tail:continue
            with scratch.open(mode) as sink:sink.write(tail)
            loc+=len(tail); mode='ab'
        except FileNotFoundError:
            continue
    return loc


def resume(start):
    stop,base=target(start); width=stop-start
    ready=base.with_suffix('.part'); scratch=base.with_suffix('.resume')
    old_pos=-1; failures=0
    while not META.exists() and not is_ready(ready,width):
        position=salvage(base,scratch)
        if position>=width:
            assert position==width
            scratch.replace(ready)
            return True
        last=min(stop-1,start+position+CAP-1)
        url=ORIGINS[failures%len(ORIGINS)]
        try:
            with requests.get(url,headers={'Range':f'bytes={start+position}-{last}','Accept-Encoding':'identity'},
                              timeout=(12,40),stream=True) as response:
                m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',response.headers.get('Content-Range',''))
                if response.status_code!=206 or not m or tuple(map(int,m.groups()))!=(start+position,last,SIZE):
                    raise OSError(f'HTTP {response.status_code} {response.headers.get("Content-Range")}')
                with scratch.open('ab') as file:
                    for payload in response.iter_content(1<<16):
                        if META.exists() or is_ready(ready,width):return True
                        file.write(payload)
            old_pos=-1;failures=0
        except (OSError,requests.RequestException) as exc:
            advanced=scratch.exists() and scratch.stat().st_size>position
            if old_pos==position and not advanced:failures+=1
            else:failures=1
            old_pos=position
            if not advanced and failures in (4,8,12):print('retry',start+position,str(exc)[:200],flush=True)
            if failures>=16:raise OSError(f'Range {start}-{stop}: {exc}')
            time.sleep(min(17,1.5*failures)+random.random())
    return True


def assemble(starts):
    if META.exists():return
    md5=hashlib.md5();sha=hashlib.sha256()
    staging=ROOT/(NAME+f'.rescue-{os.getpid()}')
    with staging.open('wb') as sink:
        for start in starts:
            stop,base=target(start)
            with base.with_suffix('.part').open('rb') as f:
                while data:=f.read(1<<22):
                    md5.update(data);sha.update(data);sink.write(data)
        assert sink.tell()==SIZE
    assert md5.hexdigest()==MD5,md5.hexdigest()
    staging.replace(ROOT/NAME)
    info=dict(dataset='Zenodo 20433104 v2',file=NAME,size=SIZE,md5=MD5,sha256=sha.hexdigest(),
              download_date='2026-12-03',origins=ORIGINS,transfer='verified resumable partial ranges')
    temp=META.with_suffix('.rescue');temp.write_text(json.dumps(info,indent=2)+'\n');temp.replace(META)
    print(info,flush=True)


if __name__=='__main__':
    (ROOT/'marginal_rescue.pid').write_text(f'{os.getpid()}\n')
    all_starts=list(range(0,SIZE,CHUNK))
    preference={}
    for start in all_starts:
        stop,base=target(start)
        if is_ready(base.with_suffix('.part'),stop-start):continue
        preference[start]=salvage(base,base.with_suffix('.resume'))
    print('Preserved partial range prefixes',sum(preference.values()),'bytes',flush=True)
    with ThreadPoolExecutor(max_workers=24) as pool:
        work={pool.submit(resume,start):start for start in sorted(preference,key=preference.get,reverse=True)}
        for count,t in enumerate(as_completed(work),1):
            if t.result() and count%5==0:print('rescue has verified',count,'of',len(work),'additional ranges',flush=True)
    assemble(all_starts)
