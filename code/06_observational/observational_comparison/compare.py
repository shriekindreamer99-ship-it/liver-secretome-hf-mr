"""Locked descriptive comparison of Shah incident-HF HR and frozen HERMES2 HF OR."""
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re

from openpyxl import load_workbook

PROJECT = Path(__file__).resolve().parents[2]
OUT = PROJECT / 'outputs'
WORK = Path(__file__).resolve().parent
DEST = OUT / 'observational_comparison'
SOURCE = PROJECT / 'work/observational_precheck/shah/41467_2023_44680_MOESM17_ESM.xlsx'
MODELS = {
    'fixed': 'Shah_meta_fixed',
    'hunt3': 'Shah_HUNT3',
    'aric_v3': 'Shah_ARIC_V3',
    'aric_v5': 'Shah_ARIC_V5',
    'random': 'Shah_meta_random',
}
EXCLUDED = {'C8B', 'FGA', 'IL27'}
NO_ASSOC = 'observation_threshold_unmet'
STRICT_UNRESOLVED = 'strict_A_threshold_unmet'
NO_PAIR = 'D'
BCAP = 0.05
SEQ = re.compile(r'SeqId_(\d+_\d+)')


def csv_rows(path):
    with path.open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def sha(path):
    with path.open('rb') as file:
        return hashlib.file_digest(file, 'sha256').hexdigest()


def write(name, rows):
    assert rows, name
    with (DEST / name).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def verify_inputs():
    expected = (WORK / 'rule_lock_sha256.txt').read_text().split()[0]
    path = OUT / 'observational_comparison_rules.md'
    assert sha(path) == sha(WORK / path.name) == expected
    assert expected in (OUT / 'deviation_log.md').read_text()
    refs = [
        (OUT/'final_two/final_two_sha256.txt','outputs/mr_main_results.csv'),
        (OUT/'analysis_freeze_sha256.txt','outputs/evidence_tiers.csv'),
        (OUT/'final_addendum_freeze_sha256.txt','outputs/final_addendum/coloc_classes_54_relabelled.csv'),
    ]
    for manifest, file in refs:
        expected_file_sha = next(row.split()[0] for row in manifest.read_text().splitlines() if row.split()[1] == file)
        assert sha(PROJECT / file) == expected_file_sha, file
    receipts = json.loads((SOURCE.parent/'download_receipts.json').read_text())
    receipt = next(r for r in receipts if Path(r['file']).name == SOURCE.name)
    assert sha(SOURCE) == receipt['sha256']
    return expected


@dataclass(frozen=True)
class Interval:
    estimate: float
    low: float
    high: float

    def __post_init__(self):
        assert all(math.isfinite(v) for v in (self.estimate, self.low, self.high))
        assert self.low <= self.estimate <= self.high


@dataclass(frozen=True)
class Observation:
    effect: Interval
    p_bonferroni: float
    source_row: int
    seqid: str


def observation(source_rows, model, mapping):
    number = int(mapping['selected_source_row'])
    row = source_rows[number]
    term = SEQ.fullmatch(row['term']).group(1)
    assert term == mapping['selected_observational_seqid'], (model,mapping['gene'],term)
    if model in ('random','fixed'):
        prefix = 'fe' if model == 'fixed' else 'me'
        est,low,high,p = [row[f'{prefix}.{key}'] for key in ('HR','ci.low','ci.high','pval.bfAdj')]
    else:
        src = {'hunt3':'HUNT','aric_v3':'Visit 3','aric_v5':'Visit 5'}
        assert row['src'] == src[model], (model,number)
        est,low,high,p = [row[key] for key in ('estimate','conf.low','conf.high','adjPValueBonf')]
    assert 0 < low <= est <= high and 0 <= p <= 1, (model,term)
    if p < BCAP:
        assert (high < 1 or low > 1), (model,term,'significant without an interval on one side')
    return Observation(Interval(math.log(est),math.log(low),math.log(high)),p,number,term)


def classify(obs, gen):
    """All interval boundaries are inclusive; the directional exclusion is strict."""
    if obs.p_bonferroni >= BCAP:
        return NO_ASSOC,False,False,NO_ASSOC,False
    h = obs.effect
    direction = 1 if h.estimate > 0 else -1
    assert h.estimate != 0
    g_min,g_max = sorted((direction*gen.low,direction*gen.high))
    obs_point = direction*h.estimate
    if g_max < obs_point:
        opposite = g_max < 0
        nearest = h.low if direction > 0 else h.high
        strict = direction*nearest > 0 and g_max < direction*nearest
        return 'A',opposite,False,'A' if strict else STRICT_UNRESOLVED,opposite and strict
    includes_point = g_min <= obs_point <= g_max
    includes_null = g_min <= 0 <= g_max
    if includes_point and includes_null:
        return 'B',False,False,'B',False
    if includes_point and g_min > 0:
        return 'C',False,False,'C',False
    assert g_min > obs_point and g_min > 0
    return 'C',False,True,'C',False


def load_shah():
    book=load_workbook(SOURCE,read_only=True,data_only=True)
    data={}
    for tab,line in [('Supplemental Figure 4',1),('Figure 2a and 2b',3)]:
        rows=book[tab].iter_rows(min_row=line,values_only=True)
        header=next(rows)
        data[tab]={i:{k:v for k,v in zip(header,row) if k is not None}
                   for i,row in enumerate(rows,line+1)}
    book.close()
    return data


def prepare():
    m = {model:{} for model in MODELS}
    for r in csv_rows(OUT/'protein_mapping.csv'):
        relevant=[k for k,v in MODELS.items() if v==r['dataset']]
        if relevant:
            m[relevant[0]][r['gene']]=r
    genes=set(m['fixed'])
    assert len(genes)==117 and all(set(v)==genes for v in m.values())
    eligible={g for g,r in m['fixed'].items() if r['can_pair_with_hermes2']=='True'}
    assert len(eligible)==89 and not (eligible & EXCLUDED)
    for v in m.values():
        assert {g for g,r in v.items() if r['can_pair_with_hermes2']=='True'}==eligible
        assert all(v[g]['selected_observational_seqid']==m['fixed'][g]['selected_observational_seqid'] for g in eligible)
    mr_fields=('gene','assay','platform','lead_snp','hermes_harmonization','hermes_beta','hermes_ci_low','hermes_ci_high')
    genetic = {r['gene']:{key:r[key] for key in mr_fields} for r in csv_rows(OUT/'mr_main_results.csv')}
    assert set(genetic)==genes and sum(r['hermes_harmonization']=='retained' for r in genetic.values())==98
    tiers={r['gene']:r['tier'] for r in csv_rows(OUT/'evidence_tiers.csv')}
    coloc=defaultdict(list)
    for r in csv_rows(OUT/'final_addendum/coloc_classes_54_relabelled.csv'):
        if r['outcome']=='hermes':
            coloc[r['gene']].append(r)
    return m,eligible,genetic,tiers,coloc


def obs_export(model, obs, gen, eligible):
    if obs:
        fields = dict(hr=math.exp(obs.effect.estimate),ci_low=math.exp(obs.effect.low),
                      ci_high=math.exp(obs.effect.high),bonferroni_p=obs.p_bonferroni,
                      associated=obs.p_bonferroni < BCAP,source_row=obs.source_row,seqid=obs.seqid)
    else:
        fields = dict.fromkeys(('hr','ci_low','ci_high','bonferroni_p','associated','source_row','seqid'),'')
    if eligible:
        cat, prime, plus, strict, strict_prime = classify(obs,gen)
    else:
        cat, prime, plus, strict, strict_prime = NO_PAIR,False,False,NO_PAIR,False
    fields.update(category=cat,a_prime=prime,c_plus=plus,strict_category=strict,strict_a_prime=strict_prime)
    return {f'{model}_{k}':v for k,v in fields.items()}


def analyze():
    rule_sha=verify_inputs()
    mapping,eligible,genetic,tiers,coloc=prepare()
    obs_rows=load_shah()
    result=[]
    for gene,g in sorted(genetic.items()):
        match=mapping['fixed'][gene]
        assert match['frozen_assay']==g['assay'] and match['frozen_platform']==g['platform']
        assert (match['hermes2_testable']=='True')==(g['hermes_harmonization']=='retained')
        assert all((part[gene]['selected_observational_seqid']==match['selected_observational_seqid']) for part in mapping.values())
        retained=g['hermes_harmonization']=='retained'
        logor=Interval(*(float(g[k]) for k in ('hermes_beta','hermes_ci_low','hermes_ci_high'))) if retained else None
        d_reason= ('' if gene in eligible else g['hermes_harmonization'] if not retained else
                   'observational_target_unresolved' if match['match_level']=='ambiguous' else
                   'observational_assay_unmatched' if match['match_level']=='unmatched' else 'observation_fields_unverified')
        assays=sorted(coloc[gene],key=lambda r:(r['platform'],r['assay']))
        row=dict(gene=gene,genetic_platform=g['platform'],genetic_assay=g['assay'],lead_snp=g['lead_snp'],
                 genetic_harmonization=g['hermes_harmonization'],observational_match_level=match['match_level'],
                 observational_match_flags=match['flags'],observation_eligible=match['interpretable_observation']=='True',
                 pairable=gene in eligible,category_D_reason=d_reason,
                 genetic_or=math.exp(logor.estimate) if logor else '',
                 genetic_ci_low=math.exp(logor.low) if logor else '',
                 genetic_ci_high=math.exp(logor.high) if logor else '',
                 genetic_log_or=logor.estimate if logor else '',genetic_log_ci_low=logor.low if logor else '',
                 genetic_log_ci_high=logor.high if logor else '',
                 frozen_evidence_tier=tiers.get(gene,''),
                 frozen_stage2_hermes_coloc_grouping='|'.join(f"{r['platform']} [{r['assay']}] {r['grouping']}" for r in assays),
                 frozen_stage2_hermes_coloc_pass='|'.join(f"{r['platform']} [{r['assay']}] {r['passes']}" for r in assays))
        for model,per_cohort in mapping.items():
            m=per_cohort[gene]
            has_obs=m['interpretable_observation']=='True' and gene not in EXCLUDED
            inputs=obs_rows['Supplemental Figure 4' if model in ('fixed','random') else 'Figure 2a and 2b']
            obs=observation(inputs,model,m) if has_obs else None
            row.update(obs_export(model,obs,logor,gene in eligible))
        if gene in eligible:
            f=observation(obs_rows['Supplemental Figure 4'],'fixed',match)
            row.update(fixed_log_hr=f.effect.estimate,fixed_log_ci_low=f.effect.low,fixed_log_ci_high=f.effect.high)
        else:
            row.update(fixed_log_hr='',fixed_log_ci_low='',fixed_log_ci_high='')
        result.append(row)
    assert len(result)==117 and sum(r['pairable'] for r in result)==89
    assert len({r['gene'] for r in result})==117
    write('supplement_protein_comparison.csv',result)
    write('category_counts.csv',summarize(result))
    write('sensitivity_transitions.csv',transitions(result))
    write('category_D_reasons.csv',d_reasons(result))
    figdata=[{k:r[k] for k in ['gene','fixed_category','fixed_a_prime','fixed_c_plus','fixed_log_hr',
                               'fixed_log_ci_low','fixed_log_ci_high','genetic_log_or',
                               'genetic_log_ci_low','genetic_log_ci_high']} for r in result if r['pairable']]
    write('figure_source_data.csv',figdata)
    metadata=dict(rule_sha256=rule_sha,shah_source_sha256=sha(SOURCE),mapping_sha256=sha(OUT/'protein_mapping.csv'),
                  genetic_result_sha256=sha(OUT/'mr_main_results.csv'),p_adjustment='Shah source Bonferroni',
                  fixed_p_column='fe.pval.bfAdj',n_frozen=117,n_pairable=89,
                  n_observation_threshold_met=sum(r['fixed_associated'] is True and r['pairable'] for r in result))
    (WORK/'comparison_provenance.json').write_text(json.dumps(metadata,indent=2)+'\n')


def summarize(rows):
    output=[]
    for model in MODELS:
        for version, field, prime_flag in [('main','category','a_prime'),('strict_A','strict_category','strict_a_prime')]:
            counts=Counter(r[f'{model}_{field}'] for r in rows)
            assoc=89-counts[NO_ASSOC]
            assert counts['A']+counts['B']+counts['C']+counts[STRICT_UNRESOLVED]==assoc
            counts['A_prime_subset']=sum(r[f'{model}_{prime_flag}'] for r in rows)
            counts['C_plus_subset']=sum(r[f'{model}_c_plus'] for r in rows)
            categories=['A','A_prime_subset','B','C','C_plus_subset',NO_ASSOC,NO_PAIR]
            if version=='strict_A':
                categories.insert(5,STRICT_UNRESOLVED)
            for category in categories:
                n=counts[category]
                output.append(dict(observation_model=model,classification=version,category=category,count=n,
                                   paired_denominator=89,paired_fraction=(n/89 if category!='D' else ''),
                                   observationally_associated_denominator=assoc,
                                   observationally_associated_fraction=n/assoc if assoc and category not in (NO_ASSOC,'D') else '',
                                   frozen_denominator=117,frozen_fraction=n/117,
                                   is_nested_subset=category in ('A_prime_subset','C_plus_subset')))
    return output


def transitions(rows):
    categories=[NO_ASSOC,'A','B','C']
    output=[]
    for model in list(MODELS)[1:]:
        counts=Counter((r['fixed_category'],r[f'{model}_category']) for r in rows if r['pairable'])
        assert sum(counts.values())==89 and all(a in categories and b in categories for a,b in counts)
        output.extend(dict(sensitivity_model=model,primary_category=a,sensitivity_category=b,count=counts[a,b])
                      for a in categories for b in categories)
    return output


def d_reasons(rows):
    groups=defaultdict(list)
    for r in rows:
        if r['category_D_reason']:
            groups[r['category_D_reason']].append(r['gene'])
    assert sum(map(len,groups.values()))==28
    return [dict(reason=k,count=len(v),genes='|'.join(v)) for k,v in sorted(groups.items())]


if __name__=='__main__':
    analyze()
