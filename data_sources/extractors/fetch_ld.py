import csv
import gzip
import re
import struct
import sys
import time
import zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

work = Path("work")
ld = work / "ld"
base = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
        "1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/")
start_bin = 4681

def retry(url, **kwargs):
    for attempt in range(3):
        try:
            response = requests.get(url, timeout=(10,40), **kwargs)
            response.raise_for_status()
            return response
        except requests.RequestException:
            if attempt == 2:
                raise
            time.sleep(0.5 * (attempt+1))

def tabix_chunks(index, positions, name):
    data = gzip.decompress(index)
    assert data[:4] == b"TBI\x01"
    n_ref, fmt, seq_col, beg_col, end_col, meta, skip, name_len = struct.unpack_from("<8i", data, 4)
    assert fmt == 2 and n_ref == 1 and seq_col == 1 and beg_col == 2, (n_ref,fmt,seq_col,beg_col)
    assert data[36:36+name_len].rstrip(b"\0").decode() == name
    target_bins = {start_bin + ((pos-1) >> 14) for pos in positions}
    p = 36 + name_len
    n_bins, = struct.unpack_from("<i", data, p)
    p += 4
    ranges = []
    for _ in range(n_bins):
        b, n_chunks = struct.unpack_from("<2I", data, p)
        p += 8
        if b in target_bins:
            for j in range(n_chunks):
                v_start, v_end = struct.unpack_from("<2Q", data, p + j*16)
                ranges.append((v_start >> 16, (v_end >> 16) + 65536))
        p += 16 * n_chunks
    return ranges

def bgzf_text(blob):
    offset = 0
    chunks = []
    while offset + 18 <= len(blob):
        assert blob[offset:offset+4] == b"\x1f\x8b\x08\x04", (offset,blob[offset:offset+8])
        extra_length = int.from_bytes(blob[offset+10:offset+12], "little")
        assert blob[offset+12:offset+16] == b"BC\x02\x00" and extra_length == 6
        size = 1 + int.from_bytes(blob[offset+16:offset+18], "little")
        if offset + size > len(blob):
            break
        chunks.append(zlib.decompress(blob[offset:offset+size], wbits=31))
        offset += size
    assert chunks
    return b"".join(chunks)

def get_bytes(url, lo, hi):
    r = retry(url, headers={"Range":f"bytes={lo}-{hi-1}"})
    match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers.get("Content-Range",""))
    assert r.status_code == 206 and match, (r.status_code, r.url)
    start, end, size = map(int, match.groups())
    assert start == lo and end == min(hi,size)-1 and len(r.content) == end-start+1, (lo,hi,start,end,size)
    return r.content

def merge(ranges):
    merged = []
    for lo, hi in sorted(ranges):
        if merged and lo <= merged[-1][1] + 25000 and hi-merged[-1][0] <= 4_000_000:
            merged[-1][1] = max(hi,merged[-1][1])
        else:
            merged.append([lo,hi])
    return sorted({tuple(x) for x in merged})

def fetch_chrom(task):
    chr, positions = task
    name = f"chr{chr}"
    suffix = ".v2" if chr == "X" else ""
    filename = f"1kGP_high_coverage_Illumina.{name}.filtered.SNV_INDEL_SV_phased_panel{suffix}.vcf.gz"
    url = base + filename
    index_path = ld / f"{name}.vcf.gz.tbi"
    if not index_path.exists():
        index_path.write_bytes(retry(url+".tbi").content)
    ranges = merge(tabix_chunks(index_path.read_bytes(),positions,name))
    header = next(h for h in bgzf_text(get_bytes(url,0,131072)).split(b"\n") if h.startswith(b"#CHROM\t"))
    hdr = header.decode().split("\t")
    subset = [j for j,s in enumerate(hdr[9:],9) if s in eur]
    assert len(subset) == 503, (name,len(subset))
    pos_bytes = {str(i).encode() for i in positions}
    bases = {b"A",b"C",b"G",b"T"}
    prefix = (name+"\t").encode()
    def pull(rng):
        rows = []
        for line in bgzf_text(get_bytes(url,*rng)).split(b"\n"):
            if not line.startswith(prefix):
                continue
            lead = line.split(b"\t",8)
            if len(lead) < 9 or lead[1] not in pos_bytes or lead[3] not in bases or lead[4] not in bases:
                continue
            cols = line.split(b"\t")
            if len(cols) != len(hdr):
                continue  # final partial line of a BGZF query
            assert cols[8] == b"GT", (name,cols[1],cols[8])
            rows.append(b"\t".join(cols[:9]+[cols[j] for j in subset]))
        return rows
    with ThreadPoolExecutor(max_workers=3) as ex:
        rows = set(row for ls in ex.map(pull, ranges) for row in ls)
    out = ld / f"{name}.eur.vcf"
    with out.open("wb") as f:
        f.write(("\t".join(hdr[:9]+[hdr[j] for j in subset]) + "\n").encode())
        for row in sorted(rows, key=lambda line:int(line.split(b"\t",2)[1])):
            f.write(row+b"\n")
    print(name, "positions",len(positions),"ranges",len(ranges),"matched",len(rows),flush=True)

with (work / "onekg_panel").open() as f:
    eur = {r["sample"] for r in csv.DictReader(f,delimiter="\t") if r["super_pop"] == "EUR"}
assert len(eur)==503

if __name__ == "__main__":
    with (work/"candidates.csv").open() as f:
        positions = defaultdict(set)
        for row in csv.DictReader(f):
            positions[row["chr"]].add(int(row["pos"]))
    chosen = set(sys.argv[1:])
    tasks = [(c,p) for c,p in positions.items()
             if (not chosen or c in chosen) and not (ld/f"chr{c}.eur.vcf").exists()]
    with ThreadPoolExecutor(max_workers=5) as ex:
        futures = {ex.submit(fetch_chrom,task):task[0] for task in tasks}
        from concurrent.futures import as_completed
        for future in as_completed(futures):
            try:
                future.result()
            except Exception as error:
                print("ERROR",futures[future],repr(error),flush=True)
