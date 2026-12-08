import csv
import hashlib
import json
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from collect_p3_inputs import WORK

sys.path.insert(0, str(Path("work").resolve()))
import fetch_ld


def coordinates(path, chrom):
    if not path.exists():
        return set()
    with path.open() as stream:
        return {int(line.split("\t", 2)[1]) for line in stream if line.startswith(f"chr{chrom}\t")}


def fetch(job):
    chrom, positions = job
    fetch_ld.fetch_chrom((chrom, positions))
    return chrom


if __name__ == "__main__":
    eligible = WORK / "p8_eligible.csv"
    positions = defaultdict(set)
    if eligible.exists():
        with eligible.open() as stream:
            for r in csv.DictReader(stream):
                positions[r["chr"]].add(int(r["pos"]))
    dest = WORK / "p8_ld"
    dest.mkdir(exist_ok=True)
    fetch_ld.ld = dest
    tasks = []
    for chrom, requested in sorted(positions.items()):
        cache_name = f"chr{chrom}.eur.vcf"
        known = coordinates(Path("work/ld") / cache_name, chrom) | coordinates(WORK / "ld" / cache_name, chrom)
        needed = sorted(requested - known)
        print(chrom, "P8 target positions", len(requested), "new", len(needed), flush=True)
        if needed:
            idx = f"chr{chrom}.vcf.gz.tbi"
            old = Path("work/ld") / idx
            if old.exists() and not (dest / idx).exists():
                (dest / idx).symlink_to(old.resolve())
            tasks.append((chrom, needed))
    with ThreadPoolExecutor(max_workers=4) as pool:
        retrieved = list(pool.map(fetch, tasks))
    certificate = {"eligible_sha256": hashlib.sha256(eligible.read_bytes() if eligible.exists() else b"").hexdigest(),
                   "target_chromosomes": sorted(positions), "retrieved_chromosomes": retrieved,
                   "target_positions": sum(map(len, positions.values()))}
    (WORK / "p8_ld_certificate.json").write_text(json.dumps(certificate, indent=2) + "\n")
