"""Retrieve the indexed APOH window from the Pan-UKB public release."""
import csv
import gzip
import hashlib
import io
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

sys.path.insert(0, str(Path('work/c1').resolve()))
from get_remote_outcome import bgzf_text, get_range, indexed_regions

ROOT = Path('work/c2/final_lipid')
HOST = 'https://pan-ukb-us-east-1.s3.amazonaws.com'
MANIFEST = f'{HOST}/sumstats_release/phenotype_manifest.tsv.bgz'
FIELDS = {'ApoB': '30640', 'LDL-C': '30780', 'TG': '30870'}
START, END = 63710580, 64710580


def digest(data):
    return hashlib.sha256(data).hexdigest()


def download(url):
    response = requests.get(url, timeout=(10, 45))
    response.raise_for_status()
    return response.content


def retrieve(item):
    trait, field = item
    folder = ROOT / field
    folder.mkdir(exist_ok=True)
    file = f'biomarkers-{field}-both_sexes-irnt.tsv.bgz'
    url = f'{HOST}/sumstats_flat_files/{file}'
    index_url = f'{url}.tbi'
    index = download(index_url)
    points = {START-1000, END+1000, *range(START-1000, END+1000, 8192)}
    spans, chr_col, pos_col, chunks = indexed_regions(index, {'17': points})
    assert len(chunks)==len(points) and min(chunks.values())>0
    lo, hi = min(start for start, end in spans), max(end for start, end in spans)
    header = bgzf_text(get_range([url], folder, 0, 65536)).splitlines()[0]
    block = get_range([url], folder, lo, hi)
    lines = []
    observed = []
    for line in bgzf_text(block).split(b'\n')[1:-1]:
        cols = line.split(b'\t', maxsplit=2)
        if cols[chr_col] != b'17' or not cols[pos_col].isdigit():
            continue
        pos = int(cols[pos_col])
        observed.append(pos)
        if START <= pos <= END:
            lines.append(line)
    assert min(observed)<START and max(observed)>END and len(lines)>1000
    region = b'\n'.join([header, *lines])+b'\n'
    (folder / 'region_grch37.tsv').write_bytes(region)
    (folder / file).with_suffix('.bgz.tbi').write_bytes(index)
    result = dict(trait=trait, field=field, url=url, index_url=index_url, index_sha256=digest(index),
                  range_bytes=[lo, hi-1], range_sha256=digest(block), region_sha256=digest(region),
                  published_region_rows=len(lines), covered_grch37=[min(observed), max(observed)])
    print(trait, len(lines), file, flush=True)
    return result


if __name__ == '__main__':
    manifest = download(MANIFEST)
    records = csv.DictReader(io.StringIO(gzip.decompress(manifest).decode()), delimiter='\t')
    selected = {r['phenocode']: r for r in records if r['phenocode'] in FIELDS.values()
                and r['trait_type']=='biomarkers' and r['pheno_sex']=='both_sexes' and r['modifier']=='irnt'}
    assert set(selected)==set(FIELDS.values())
    (ROOT / 'pan_phenotypes.json').write_text(json.dumps(selected, indent=2)+'\n')
    with ThreadPoolExecutor(max_workers=3) as pool:
        retrieved = list(pool.map(retrieve, FIELDS.items()))
    (ROOT / 'lipid_source.json').write_text(json.dumps(dict(retrieved_on='2026-12-03',
        manifest=MANIFEST, manifest_sha256=digest(manifest), study=retrieved), indent=2)+'\n')
