import csv
import gzip
import hashlib
import json
import re
import struct
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

sys.path.insert(0, str(Path("work").resolve()))
from fetch_ld import bgzf_text

ROOT = Path("work/c1")
LV_NAME = "GCST90797578.h.tsv.gz"
EBI_PATH = "/pub/databases/gwas/summary_statistics/GCST90797001-GCST90798000/GCST90797578/harmonised/"
FINN = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_HEARTFAIL.gz"
OUTCOMES = {
    "lv_mass": ([host + EBI_PATH + LV_NAME for host in
                 ("https://ftp.ebi.ac.uk", "http://ftp.ebi.ac.uk", "https://hl-xfer-public.ebi.ac.uk",
                  "http://hl-xfer-public.ebi.ac.uk")], Path("work/b1/inputs") / (LV_NAME + ".tbi")),
    "finngen": ([FINN], ROOT / "inputs/finngen_R12_I9_HEARTFAIL.gz.tbi"),
}


def chrom_name(name):
    s = name.strip().removeprefix("chr").upper()
    return "X" if s == "23" else s


def targets_from_lock():
    locked = Path("outputs/c1_stage1_leads.csv")
    expected = "cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030"
    assert hashlib.sha256(locked.read_bytes()).hexdigest() == expected
    positions = defaultdict(set)
    with locked.open() as stream:
        for r in csv.DictReader(stream):
            positions[chrom_name(r["chr_hg38"])].add(int(r["pos_hg38"]))
    return positions


def indexed_regions(binary, sites):
    raw = gzip.decompress(binary)
    assert raw[:4] == b"TBI\x01"
    count, _, chrom_col, pos_col, _, _, _, name_len = struct.unpack_from("<8i", raw, 4)
    names = raw[36:36 + name_len].rstrip(b"\0").decode().split("\0")
    assert len(names) == count
    ptr = 36 + name_len
    spans = set()
    coverage = {}
    for native in names:
        n_bins = struct.unpack_from("<i", raw, ptr)[0]
        ptr += 4
        bins = {}
        for _ in range(n_bins):
            bid, n_chunks = struct.unpack_from("<2I", raw, ptr)
            ptr += 8
            bins[bid] = [struct.unpack_from("<QQ", raw, ptr + 16*j) for j in range(n_chunks)]
            ptr += 16*n_chunks
        n_intervals = struct.unpack_from("<i", raw, ptr)[0]
        ptr += 4
        linear = struct.unpack_from(f"<{n_intervals}Q", raw, ptr)
        ptr += n_intervals*8
        chrom = chrom_name(native)
        for pos in sorted(sites.get(chrom, [])):
            p0 = pos - 1
            i = p0 >> 14
            offset = linear[i] if i < n_intervals else 0
            next_offset = next((v for v in linear[i+1:] if v > offset), None)
            bins_for_point = (0, 1 + (p0 >> 26), 9 + (p0 >> 23), 73 + (p0 >> 20),
                              585 + (p0 >> 17), 4681 + (p0 >> 14))
            used = []
            for key in bins_for_point:
                for start, end in bins.get(key, ()):
                    start = max(start, offset)
                    end = min(end, next_offset) if next_offset else end
                    if start < end:
                        span = (start >> 16, (end >> 16) + 65536)
                        spans.add(span)
                        used.append(span)
            coverage[f"{chrom}:{pos}"] = len(set(used))
    return sorted(spans), chrom_col - 1, pos_col - 1, coverage


def merge_nearby(spans):
    merged = []
    for lo, hi in spans:
        if merged and lo <= merged[-1][1] and hi-merged[-1][0] <= 280000:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return list(map(tuple, merged))


def get_range(origins, folder, lo, hi):
    cache = folder / f"{lo}-{hi}.bgzf"
    if cache.exists():
        return cache.read_bytes()
    error = ""
    for attempt in range(max(5, len(origins)*2)):
        url = origins[attempt % len(origins)]
        try:
            headers = {"Range": f"bytes={lo}-{hi-1}", "Accept-Encoding": "identity"}
            with requests.get(url, headers=headers, timeout=(8, 18), stream=True) as r:
                m = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", r.headers.get("Content-Range", ""))
                if r.status_code != 206 or not m:
                    raise OSError(f"HTTP {r.status_code} with no valid range")
                first, last, total = map(int, m.groups())
                if first != lo or last != min(hi, total) - 1:
                    raise OSError("Wrong range")
                payload = r.content
                if len(payload) != last - first + 1:
                    raise OSError("Truncated range")
            bgzf_text(payload)
            tmp = cache.with_suffix(".incoming")
            tmp.write_bytes(payload)
            tmp.replace(cache)
            return payload
        except (requests.RequestException, OSError, ValueError) as e:
            error = str(e)
            time.sleep(0.15 * (attempt + 1))
    raise OSError(f"Unable to verify byte range {lo}-{hi}: {error}")


def run(which):
    origins, index_path = OUTCOMES[which]
    positions = targets_from_lock()
    folder = ROOT / "cache" / which
    folder.mkdir(exist_ok=True)
    index = index_path.read_bytes()
    ranges, cc, pc, coverage = indexed_regions(index, positions)
    spans = merge_nearby(ranges)
    print(which, len(spans), "ranges for", sum(map(len, positions.values())), "positions",
          sum(hi-lo for lo, hi in spans), "bytes", flush=True)
    header_raw = bgzf_text(get_range(origins, folder, 0, 65536)).splitlines()[0]
    header = header_raw.decode().split("\t")
    assert header[cc].lstrip("#") in {"hm_chrom", "chromosome", "hm_chromosome", "chrom"} and header[pc] in {
        "hm_pos", "base_pair_location", "position", "pos"}
    sites = {(c.encode(), str(p).encode()) for c, values in positions.items() for p in values}
    finished = 0
    def read_block(span):
        out = set()
        for row in bgzf_text(get_range(origins, folder, *span)).splitlines():
            cols = row.split(b"\t")
            if len(cols) == len(header) and (cols[cc].removeprefix(b"chr").replace(b"23", b"X"), cols[pc]) in sites:
                out.add(row)
        return out
    found = set()
    with ThreadPoolExecutor(max_workers=12 if which == "lv_mass" else 10) as pool:
        for part in pool.map(read_block, spans):
            found.update(part)
            finished += 1
            if finished % 25 == 0:
                print(which, finished, "/", len(spans), "cached ranges", flush=True)
    out = ROOT / f"{which}_hits.tsv"
    with out.open("wb") as f:
        f.write(header_raw + b"\n")
        for row in sorted(found):
            f.write(row + b"\n")
    covered = {(chrom_name(cols[cc].decode()), int(cols[pc])) for cols in (r.split(b"\t") for r in found)}
    manual = dict(index_sha256=hashlib.sha256(index).hexdigest(), sources=origins, ranges=len(spans),
                  n_candidate_rows=len(found), n_queried_positions=len(sites), n_positions_with_rows=len(covered),
                  index_spans_per_genomic_position=coverage)
    (ROOT / f"{which}_retrieval.json").write_text(json.dumps(manual, indent=2) + "\n")
    print(which, len(found), "rows across", len(covered), "positions", flush=True)


if __name__ == "__main__":
    run(sys.argv[1])
