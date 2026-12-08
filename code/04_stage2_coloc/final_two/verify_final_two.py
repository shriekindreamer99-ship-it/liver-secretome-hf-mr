import csv
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path('work/final_two')
OUT = Path('outputs/final_two')
sys.path.insert(0, str(Path('work/postfreeze_estimates').resolve()))
from report_broadaway import independent_pp


def read(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def check_previous_freeze():
    records = Path('outputs/final_addendum_freeze_sha256.txt').read_text().splitlines()
    for line in records:
        expected, name = line.split(maxsplit=1)
        path = ROOT / 'deviation_log_before.md' if name == 'outputs/deviation_log.md' else Path(name)
        assert expected == sha(path), name
    return len(records)


def check_coverage():
    pair = lambda r: (r['gene'], r['outcome'])
    expected = {
        ('APOC3', 'HERMES2 HF'): (False, 1, 1, 0, 0),
        ('APOC3', 'FinnGen R12 HF'): (False, 2, 1, 0, 2),
        ('ITIH4', 'HERMES2 HF'): (False, 2, 2, 0, 0),
        ('ITIH4', 'FinnGen R12 HF'): (True, 3, 2, 0, 1),
        ('APOH', 'HERMES2 HF'): (True, 1201, 1, 1, 0),
        ('APOH', 'FinnGen R12 HF'): (True, 1217, 1, 0, 0),
    }
    summary = read(OUT / 'hf_positive_reference_coverage.csv')
    assert len(summary) == 6
    for row in summary:
        observed = (row['lead_status']=='retained', int(row['same_assay_retained']),
                    int(row['fenland_pair_confirmed']), int(row['fenland_rsid_only']), int(row['proxy_matched']))
        assert observed == expected[pair(row)], row
    effect_rows = read(OUT / 'hf_instrument_coverage_all.csv')
    for r in effect_rows:
        if not r['OR']:
            continue
        by, bx, se_y = (float(r[k]) for k in ('aligned_beta_y', 'estimated_beta_x', 'se_y'))
        beta = by / bx
        se = se_y / abs(bx)
        for key, value in [('OR', math.exp(beta)),
                           ('OR_low', math.exp(beta - 1.959963984540054 * se)),
                           ('OR_high', math.exp(beta + 1.959963984540054 * se))]:
            assert math.isclose(float(r[key]), value, rel_tol=1e-12)
    detail = read(OUT / 'published_fenland_variant_coverage.csv')
    assert len(detail) == 10 and len({(r['rsid'], r['outcome']) for r in detail}) == 10
    ld = [r for r in effect_rows if r['method']=='LD_projection_Wald_approximation']
    assert {r['snp_outcome'] for r in ld} == {'rs530885291', 'rs138326449'}
    assert all(float(r['r2']) >= 0.8 and r['outcome']=='FinnGen R12 HF' for r in ld)
    return len(effect_rows)


def check_conditional():
    group = lambda r: (r['signal'], r['platform'], r['assay'])
    rows = read(OUT / 'mst1_isolated_conditional_coloc.csv')
    assert Counter(r['signal'] for r in rows) == {'1:03': 2, '2:03': 2, '3:03': 2}
    assert Counter(r['platform'] for r in rows) == {'deCODE': 3, 'UKB_PPP': 3}
    variants = defaultdict(list)
    for row in read(ROOT / 'mst1_conditional_input.csv'):
        variants[group(row)].append(row)
    for row in rows:
        matches = variants[group(row)]
        assert len(matches) == int(row['n_shared']) == len({r['snp'] for r in matches})
        if len(matches) < 100:
            assert not any(row[f'pp_h{i}'] for i in range(5))
            continue
        independent_pp(matches, row)
        h3, h4 = float(row['pp_h3']), float(row['pp_h4'])
        expected = '共享' if h4 > .8 else '不同变异' if h3 > .8 else '后验未定'
        assert row['interpretation'] == expected, row
    source = json.loads((ROOT / 'isolated_download.json').read_text())
    assert source['verified_md5'] == source['published_md5']
    assert sha(ROOT / source['file']) == source['sha256']
    return len(rows)


if __name__ == '__main__':
    result = dict(previous_frozen_files_verified=check_previous_freeze(),
                  HF_exposure_outcome_rows_verified=check_coverage(),
                  MST1_assay_signal_rows_verified=check_conditional(),
                  check_date='2026-12-04')
    (OUT / 'verification.json').write_text(json.dumps(result, indent=2) + '\n')
    print(result)
