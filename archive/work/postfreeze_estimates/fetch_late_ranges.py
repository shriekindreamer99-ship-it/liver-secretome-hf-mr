"""Fill high-offset ranges while the archive transfer advances from the front."""
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import requests
from fetch_marginal import ROOT, NAME, SIZE, CHUNK, ORIGINS


def fill(start):
    stop=min(SIZE,start+CHUNK)
    base=ROOT/'ranges'/f'{start}-{stop}'
    ready=base.with_suffix('.part')
    regular=base.with_suffix('.incoming')
    own=base.with_suffix('.assist')
    def occupied():
        return regular.exists() or ready.exists() or (ROOT/NAME).exists()
    for attempt in range(3):
        if occupied():return False
        try:
            with requests.get(ORIGINS[attempt%len(ORIGINS)],headers={'Range':f'bytes={start}-{stop-1}',
                     'Accept-Encoding':'identity'},stream=True,timeout=(9,45)) as r:
                cr=r.headers.get('Content-Range','')
                if r.status_code!=206 or cr!=f'bytes {start}-{stop-1}/{SIZE}':
                    raise IOError(f'HTTP {r.status_code} {cr}')
                with own.open('wb') as sink:
                    for chunk in r.iter_content(1<<20):
                        if occupied():return False
                        sink.write(chunk)
                    assert sink.tell()==stop-start
            if occupied():return False
            own.replace(ready)
            return True
        except (requests.RequestException,OSError,AssertionError):
            time.sleep(3*(attempt+1))
        finally:
            if own.exists():own.unlink()
    return False


if __name__=='__main__':
    planned=list(range(0,SIZE,CHUNK))
    if len(sys.argv)==3:
        lower,upper=map(int,sys.argv[1:]); scheduled=planned[lower:upper][::-1]
    else:
        scheduled=[p for p in reversed(planned) if p>=SIZE//2]
    successes=0
    with ThreadPoolExecutor(max_workers=12) as pool:
        for completed in pool.map(fill,scheduled):
            successes+=completed
            if completed and successes%5==0:print('verified high-offset ranges',successes,flush=True)
