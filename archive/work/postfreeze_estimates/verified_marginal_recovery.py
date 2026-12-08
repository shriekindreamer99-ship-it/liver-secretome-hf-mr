"""Resume the marginal package using a single writer for each partial file."""
import hashlib
import json
import os
import random
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import requests

from fetch_marginal import CHUNK, MD5, NAME, ORIGINS, ROOT, SIZE

META = ROOT / 'marginal_download.json'
ORIGINAL = ROOT / 'ranges'
RECOVERY = ROOT / 'verified_recovery'
CAP = 4 * (1 << 20)
CUTOFF = (ROOT / 'marginal_rescue.pid').stat().st_mtime_ns


def width_at(start):
    return min(CHUNK, SIZE - start)


def previous_files(start, conservative):
    width = width_at(start)
    base = ORIGINAL / f'{start}-{start + width}'
    for suffix in ('.part', '.assist', '.incoming', '.resume'):
        path = base.with_suffix(suffix)
        try:
            stat = path.stat()
        except FileNotFoundError:
            continue
        actual = stat.st_size
        if actual > width or not actual:
            continue
        reliable = suffix in ('.assist', '.incoming') or stat.st_mtime_ns < CUTOFF
        if reliable or (not conservative and suffix == '.part' and actual == width):
            yield actual, reliable, path


def adopt(start, scratch, conservative):
    width = width_at(start)
    local = scratch.stat().st_size if scratch.exists() else 0
    for avail, reliable, source in sorted(previous_files(start, conservative), reverse=True):
        if avail <= local:
            break
        try:
            with source.open('rb') as stream:
                if avail == width:
                    if reliable:
                        temporary = scratch.with_suffix('.trusted')
                        temporary.unlink(missing_ok=True)
                        os.link(source, temporary)
                        if temporary.stat().st_size != width:
                            temporary.unlink()
                            continue
                        temporary.replace(scratch)
                    else:
                        os.link(source, scratch.with_suffix('.unverified'))
                    return width
                stream.seek(local)
                data = stream.read(avail - local)
                if len(data) == avail - local:
                    with scratch.open('ab') as dest:
                        dest.write(data)
                    return avail
        except FileNotFoundError:
            continue
    return local


def fetch(start, conservative):
    width = width_at(start)
    scratch = RECOVERY / f'{start}.prefix'
    inferred = scratch.with_suffix('.unverified')
    if not conservative and inferred.is_file():
        return inferred
    stalls = 0
    while not META.exists():
        pos = adopt(start, scratch, conservative)
        if pos == width:
            return inferred if not conservative and inferred.is_file() else scratch
        last = min(width - 1, pos + CAP - 1)
        absolute = start + pos
        url = ORIGINS[(start // CHUNK + stalls) % len(ORIGINS)]
        try:
            with requests.get(url, headers={'Range': f'bytes={absolute}-{start + last}',
                                            'Accept-Encoding': 'identity'},
                              stream=True, timeout=(12, 35)) as response:
                region = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',
                                      response.headers.get('Content-Range', ''))
                if response.status_code != 206 or not region or tuple(map(int, region.groups())) != (absolute, start + last, SIZE):
                    raise OSError(f'Unexpected range HTTP {response.status_code}')
                with scratch.open('ab') as dest:
                    for blob in response.iter_content(1 << 16):
                        if META.exists():
                            return None
                        dest.write(blob)
                    if dest.tell() != last + 1:
                        raise OSError('Incomplete range')
            stalls = 0
        except (OSError, requests.RequestException) as exc:
            if scratch.exists() and scratch.stat().st_size > pos:
                stalls = 0
            else:
                stalls += 1
            if stalls in (5, 10, 20):
                print('Retrying verified source at byte', absolute, str(exc)[:120], flush=True)
            if stalls >= 24:
                raise OSError(f'No progress from byte {absolute}') from exc
            time.sleep(min(25, 2 * stalls) + random.random())
    return None


def verify(parts):
    if META.exists():
        return True
    md5 = hashlib.md5()
    sha = hashlib.sha256()
    staging = ROOT / (NAME + f'.verified-recovery-{os.getpid()}')
    with staging.open('wb') as out:
        for path in parts:
            with path.open('rb') as source:
                while data := source.read(1 << 22):
                    md5.update(data)
                    sha.update(data)
                    out.write(data)
        assert out.tell() == SIZE
    digest = md5.hexdigest()
    if digest != MD5:
        print('Re-fetching potentially mixed chunks after hash mismatch', digest, flush=True)
        staging.unlink()
        return False
    if META.exists():
        staging.unlink()
        return True
    staging.replace(ROOT / NAME)
    info = dict(dataset='Zenodo 20433104 v2', file=NAME, size=SIZE, md5=digest,
                sha256=sha.hexdigest(), download_date='2026-12-03', origins=ORIGINS,
                transfer='range recovery and official full-file MD5 verification')
    temp = META.with_suffix(f'.verified-recovery-{os.getpid()}')
    temp.write_text(json.dumps(info, indent=2) + '\n')
    temp.replace(META)
    print(info, flush=True)
    return True


if __name__ == '__main__':
    RECOVERY.mkdir(exist_ok=True)
    starts = list(range(0, SIZE, CHUNK))
    for conservative in (False, True):
        if META.exists():
            break
        priority = {s: max((n for n, _, _ in previous_files(s, conservative)), default=0) for s in starts}
        with ThreadPoolExecutor(max_workers=16) as pool:
            running = {pool.submit(fetch, s, conservative): s for s in sorted(starts, key=priority.get, reverse=True)}
            parts = {}
            for job in as_completed(running):
                parts[running[job]] = job.result()
                if len(parts) % 10 == 0:
                    print('Complete chunks in independent path', len(parts), 'of', len(starts), flush=True)
        if META.exists() or verify([parts[s] for s in starts]):
            break
    else:
        raise SystemExit('Archive did not match its official MD5')
