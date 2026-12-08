"""Prepare the nine allele-matched pairs on the locked APOH window."""
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path('work/c2').resolve()))
from prepare_cis_mr import COMPLEMENT, full_exposure, pair_key, read, regional, write

ROOT = Path('work/c2/final_lipid')
START, END = 65714462, 66714462
APOH_KEY = (66214462, 'A', 'C')


def keep_unique(buckets):
    return {k: v[0] for k, v in buckets.items() if len(v)==1}


def valid(beta, se, af):
    return math.isfinite(beta) and math.isfinite(se) and se>0 and 0<af<1


def lipid_data(field, n):
    observed = defaultdict(list)
    for r in read(ROOT / field / 'region_grch38.tsv', '\t'):
        ref, alt = r['ref'], r['alt']
        if r['chain_strand']=='-':
            ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
        site = pair_key(r['pos_hg38'], ref, alt)
        if not site or r['low_confidence_EUR'].lower() not in ('false', 'f'):
            continue
        try:
            beta, se, af = map(float, (r['beta_EUR'], r['se_EUR'], r['af_EUR']))
        except ValueError:
            continue
        if valid(beta,se,af):
            observed[site].append((beta, se, min(af,1-af), n))
    return keep_unique(observed)


def hermes_data():
    observed = defaultdict(list)
    for pos, records in regional('APOH','hermes').items():
        for r in records:
            site = pair_key(pos, r['ea'], r['oa'])
            if not site:
                continue
            try:
                beta, se, af = map(float, (r['beta'],r['se'],r['eaf']))
                n = int(r['n'])
            except ValueError:
                continue
            if valid(beta,se,af):
                observed[site].append((beta,se,min(af,1-af),n))
    return keep_unique(observed)


def locus(dataset):
    return {site:v for site,v in dataset.items() if START<=site[0]<=END}


if __name__=='__main__':
    targets = {
        'APOH_deCODE': locus(full_exposure('deCODE', '8288_27')),
        'APOH_UKB_PPP': locus(full_exposure('UKB_PPP', 'APOH_P02749_OID21072_v1')),
        'HERMES2_HF': locus(hermes_data()),
    }
    phenotype = json.loads((ROOT/'pan_phenotypes.json').read_text())
    rows = []
    for trait, field in {'ApoB':'30640', 'LDL-C':'30780', 'TG':'30870'}.items():
        n = int(phenotype[field]['n_cases_EUR'])
        study = lipid_data(field,n)
        for target, dataset in targets.items():
            overlap = sorted(study.keys() & dataset.keys())
            assert len(overlap)>100 and APOH_KEY in overlap, (target, trait, len(overlap))
            for key in overlap:
                bx, sx, maf_x, n_x = dataset[key]
                by, sy, maf_y, n_y = study[key]
                rows.append(dict(comparator=target, lipid=trait, field=field, pos=key[0],
                                 snp='17:'+':'.join(map(str,key)), bx=bx,sx=sx,maf_x=maf_x,n_x=n_x,
                                 by=by,sy=sy,maf_y=maf_y,n_y=n_y, n_target_available=len(dataset),
                                 n_lipid_EUR_available=len(study)))
            print(trait, target, len(overlap), len(study), flush=True)
    write(ROOT/'coloc_input.csv', rows)
