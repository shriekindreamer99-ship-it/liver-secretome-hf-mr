import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path("work/c1").resolve()))
from get_remote_outcome import OUTCOMES, bgzf_text, chrom_name, get_range, indexed_regions, merge_nearby

root = Path("work/c2")


if __name__ == "__main__":
    selected, gene, chrom, low, high = sys.argv[1:]
    start, end = int(low), int(high)
    origins, index = OUTCOMES[selected]
    folder = root / "cache" / selected
    folder.mkdir(exist_ok=True)
    points = set(range(((start-1)//16384)*16384+1, end, 16384)) | {start, end}
    spans, ci, pi, coverage = indexed_regions(index.read_bytes(), {chrom: points})
    header = bgzf_text(get_range(origins, folder, 0, 65536)).splitlines()[0]
    columns = header.split(b"\t")
    assert columns[ci].lstrip(b"#") in {b"chromosome", b"chrom"} and columns[pi] in {b"base_pair_location", b"pos"}

    def read_span(span):
        block = bgzf_text(get_range(origins, folder, *span))
        rows = []
        for line in block.splitlines():
            cells = line.split(b"\t")
            if len(cells) == len(columns) and cells[pi].isdigit() and chrom_name(cells[ci].decode()) == chrom:
                rows.append((int(cells[pi]), line))
        return rows

    with ThreadPoolExecutor(max_workers=9) as pool:
        entries = set(row for part in pool.map(read_span, merge_nearby(spans)) for row in part)
    seen = sorted({i for i, _ in entries})
    assert seen[0] <= start and seen[-1] >= end, (selected, seen[0], seen[-1])
    inside = sorted((i, v) for i, v in entries if start <= i <= end)
    path = root / f"{gene.lower()}_{selected}.tsv"
    with path.open("wb") as f:
        f.write(header+b"\n")
        for _, line in inside:
            f.write(line+b"\n")
    audit = {"rows": len(inside), "interval": [start, end], "bounding_positions": [seen[0], seen[-1]],
             "index_sha256": hashlib.sha256(index.read_bytes()).hexdigest(), "bins": len(coverage)}
    (root / f"{gene.lower()}_{selected}_region.json").write_text(json.dumps(audit) + "\n")
    print(selected, audit, flush=True)
