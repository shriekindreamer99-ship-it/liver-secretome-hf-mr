"""Exposure identity and availability audit. No MR estimate input or effect comparisons."""
import csv
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from openpyxl import load_workbook

WORK = Path('work/observational_precheck')
ASSAY = Path('private_inputs/exposure_sources')
ID = re.compile(r'(?:SeqId_)?(\d+)[_-](\d+)', re.I)
UNIPROT = re.compile(r'(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?')
GENE_TOKEN = re.compile(r'[A-Z][A-Z0-9-]*')


def sequence(s):
    m = ID.fullmatch(str(s).strip())
    return '_'.join(m.groups()) if m else ''


def parts(s):
    return {v for v in GENE_TOKEN.findall(str(s or '').upper()) if v not in {'NA', 'NONE', 'NULL'}}


def ids(s):
    return set(UNIPROT.findall(str(s or '').upper()))


def finite(x):
    try:
        return math.isfinite(float(x))
    except (ValueError, TypeError):
        return False


def write(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def instrument_metadata():
    def proj(path, fields):
        with Path(path).open(newline='') as f:
            return [{key:r[key] for key in fields} for r in csv.DictReader(f)]

    # Only gene/platform/assay from the exposure-only freeze. Eligible-outcome status comes
    # from the coverage-only figure input with no genetic coefficients.
    instruments = proj('outputs/c1_stage1_leads.csv', ('gene','platform','assay'))
    status = proj('outputs/manuscript/main_figures/Fig1/data/coverage_117.csv',
                  ('gene','hermes_harmonization'))
    status = {r['gene']:r['hermes_harmonization']=='retained' for r in status}
    assert len(instruments)==len(status)==117 and sum(status.values())==98

    decode = load_workbook(ASSAY/'decode2.xlsx', read_only=True, data_only=True)
    d = {}
    for r in decode['ST01'].iter_rows(min_row=4,max_col=13,values_only=True):
        sid=sequence(r[0])
        if sid:
            d[sid]=dict(gene=parts(r[3]),uni=ids(r[6]),name=str(r[2] or ''),
                        remark=str(r[4] or ''),usable=r[5]=='Yes' and r[8]=='Protein')
    decode.close()
    ukb = load_workbook(ASSAY/'sun2.xlsx', read_only=True, data_only=True)
    u={}
    for assay,_,name,_,gene,uniprot in ukb['ST3'].iter_rows(min_row=4,max_col=6,values_only=True):
        if assay:
            u[str(assay)]=dict(gene=parts(gene),uni=ids(uniprot),name=str(name or ''),
                               remark='',usable=True)
    ukb.close()
    for r in instruments:
        r['obs_relevant']=status[r['gene']]
        r['target']=(d if r['platform']=='deCODE' else u)[r['assay']]
        assert r['gene'] in r['target']['gene']
    return instruments,d


@dataclass
class Dataset:
    key: str
    source: str
    endpoint: str
    availability: str
    units_known: bool
    exact_seq_verified: bool
    records: list


def association(seq, gene, row, hr, low, high, p, uni=None):
    has_estimate=finite(hr) and float(hr)>0
    valid_interval=has_estimate and all(finite(x) and float(x)>0 for x in (low,high))         and float(low)<=float(hr)<=float(high)
    return dict(seq=sequence(seq), gene=parts(gene), uni=ids(uni), row=row,
                has_estimate=has_estimate, valid_interval=valid_interval,
                has_p=finite(p) and 0<=float(p)<=1)


def shah_sets():
    f=WORK/'shah/41467_2023_44680_MOESM17_ESM.xlsx'
    w=load_workbook(f, read_only=True, data_only=True)
    rec=defaultdict(list)
    for i,r in enumerate(w['Figure 2a and 2b'].iter_rows(min_row=4,values_only=True),4):
        if sequence(r[2]):
            rec[r[8]].append(association(r[2],r[11],i,*r[3:7]))
    assert set(rec)=={'Visit 3','Visit 5','HUNT'}
    assert all(len(x)==len({v['seq'] for v in x})==4877 for x in rec.values())
    assert len({frozenset(v['seq'] for v in x) for x in rec.values()})==1
    out=[Dataset('Shah_'+key,'Shah_2024_Figure_2a_2b','incident_all_HF','full',True,True,rec[cohort])
         for key,cohort in [('ARIC_V3','Visit 3'),('ARIC_V5','Visit 5'),('HUNT3','HUNT')]]
    for key,(effect,low,high,p) in [('fixed',(3,4,5,6)),('random',(7,8,9,10))]:
        rows=[association(r[1],r[2],i,r[effect],r[low],r[high],r[p])
              for i,r in enumerate(w['Supplemental Figure 4'].iter_rows(min_row=2,values_only=True),2)
              if sequence(r[1])]
        assert len(rows)==len({r['seq'] for r in rows})==4877
        out.append(Dataset(f'Shah_meta_{key}','Shah_2024_Supplemental_Figure_4',
                           'incident_all_HF','full_secondary_nonindependent',True,True,rows))
    w.close()
    return out


def njoroge_sets():
    # Replace these statuses from the publisher workbook only after verifying the actual tabs.
    import njoroge_tables
    return njoroge_tables.datasets(Dataset,association,sequence)


def target_form(n):
    match=[]
    text=n.lower()
    for pattern,flag in [(r'\bfragment\b|\bc3d\b','fragment'),(r'\bisoform\b','isoform'),
                         (r'kininogen.*\bhmw\b','HMW'),(r'kininogen.*\blmw\b','LMW'),
                         (r'\bcomplex\b(?! acid labile subunit)','named_complex'),
                         (r'\bdimer\b|\btrimer\b|\bpolymer\b','oligomer')]:
        if re.search(pattern,text):
            match.append(flag)
    return set(match)


def single(target):
    return target['usable'] and len(target['gene'])==1 and len(target['uni'])<=1         and all('-' not in x for x in target['uni'])


def rank_id(seq):
    return tuple(map(int,seq.split('_'))) if seq else (10**9,10**9)


def match(dataset,instrument,decode):
    g,platform,assay,t=(instrument[name] for name in ('gene','platform','assay','target'))
    frozen_seq=assay if platform=='deCODE' else ''
    eligible=[]; rejected=[]; candidate_rows=[]
    for obs in dataset.records:
        seq=obs['seq']
        a=decode.get(seq)
        gene=obs['gene']
        uni=obs['uni'] or (a['uni'] if a else set())
        source_gene = gene or (a['gene'] if a else set())
        is_exact=frozen_seq==seq and bool(frozen_seq) and dataset.exact_seq_verified
        if g not in source_gene and g not in (a['gene'] if a else ()) and not (t['uni'] & uni) and not is_exact:
            continue
        # Only the concordant single-target cases can supply a pair.
        flag=set()
        if not single(t):flag.add('frozen_assay_multitarget_or_isoform')
        if len(source_gene)>1 or len(uni)>1 or (a and (not a['usable'] or len(a['gene'])>1)):
            flag.add('observational_multitarget_or_deprecated')
        if any('-' in x for x in uni):flag.add('isoform_accession')
        if 'multiple gene id' in (a['remark'].lower() if a else ''):flag.add('observational_multitarget_or_deprecated')
        if len(gene)==1 and a and a['gene'] and gene.isdisjoint(a['gene']):
            flag.add('publisher_symbol_conflicts_with_ST01')
        if obs['uni'] and a and a['uni'] and obs['uni']!=a['uni']:
            flag.add('publisher_uniprot_conflicts_with_ST01')
        if uni and t['uni'] and uni.isdisjoint(t['uni']):
            flag.add('different_uniprot_target')
        obs_form=target_form(a['name']) if a else set()
        frozen_form=target_form(t['name'])
        if not is_exact and (obs_form or frozen_form) and (obs_form!=frozen_form):
            flag.add('different_or_unverified_target_form')
        rank=0 if is_exact else 1 if len(uni)==1 and uni==t['uni'] and a and a['usable'] else 2 if source_gene=={g} else 9
        if rank==9:flag.add('identity_unverified')
        c=dict(obs,rank=rank,uniprots=uni,flags=flag,form=obs_form)
        candidate_rows.append(c)
        (rejected if flag else eligible).append(c)
    # Selection uses assay ID and identity only; effect and CI presence do not rank candidates.
    eligible.sort(key=lambda r:(r['rank'],rank_id(r['seq']),r['row']))
    selected=eligible[0] if eligible else None
    exact_rejected=any(r['seq']==frozen_seq for r in rejected)
    if exact_rejected and (not selected or selected['seq']!=frozen_seq):
        selected=None
    flags={k for r in rejected for k in r['flags']}
    if target_form(t['name']) or (selected and selected['form']):
        flags.add('reported_protein_form')
    if len(candidate_rows)>1:flags.add('multiple_aptamers')
    if exact_rejected:flags.add('same_seqid_flagged')
    grade=({0:'exact_seqid',1:'single_target_uniprot',2:'gene_only'}[selected['rank']] if selected
           else 'ambiguous' if candidate_rows else 'unmatched')
    has_est=any(r['has_estimate'] for r in candidate_rows)
    good_fields=bool(selected and selected['valid_interval'])
    eligible_pair=bool(dataset.availability.startswith('full') and selected and good_fields and dataset.units_known)
    return dict(dataset=dataset.key,endpoint=dataset.endpoint,gene=g,hermes2_testable=instrument['obs_relevant'],
                frozen_platform=platform,frozen_assay=assay,frozen_uniprot='|'.join(sorted(t['uni'])),
                match_level=grade,selected_observational_seqid=selected['seq'] if selected else '',
                selected_observational_uniprot='|'.join(sorted(selected['uniprots'])) if selected else '',
                selected_source_row=selected['row'] if selected else '',
                n_candidates=len(candidate_rows),n_eligible_candidates=len(eligible),
                all_candidate_seqids='|'.join(r['seq'] for r in sorted(candidate_rows,key=lambda v:rank_id(v['seq']))),
                candidate_flags=';'.join(f"{q['seq']}:{','.join(sorted(q['flags']))}" for q in sorted(rejected,key=lambda v:rank_id(v['seq']))),
                flags='|'.join(sorted(flags)),observational_estimate_present=has_est,
                selected_ci_available=good_fields,selected_p_value_available=bool(selected and selected['has_p']),
                effect_unit_verified=dataset.units_known,cross_platform=bool(selected and platform=='UKB_PPP'),
                interpretable_observation=eligible_pair,can_pair_with_hermes2=eligible_pair and instrument['obs_relevant'])


def count(dataset,rows):
    by=lambda k:sum(r[k] for r in rows)
    grade=Counter(r['match_level'] for r in rows)
    coverage=dict(dataset=dataset.key,source=dataset.source,endpoint=dataset.endpoint,
                  source_status=dataset.availability,source_aptamers=len(dataset.records),
                  frozen_denominator=117,hermes2_testable_denominator=98,
                  observational_estimate_117=by('observational_estimate_present'),
                  interpretable_117=by('interpretable_observation'),
                  interpretable_pct_117=round(by('interpretable_observation')*100/117,2),
                  paired_98=by('can_pair_with_hermes2'),
                  paired_pct_98=round(by('can_pair_with_hermes2')*100/98,2),
                  paired_pct_117=round(by('can_pair_with_hermes2')*100/117,2),
                  exact_seqid_paired_98=sum(r['can_pair_with_hermes2'] and r['match_level']=='exact_seqid' for r in rows),
                  exact_seqid=grade['exact_seqid'],uniprot_single_target=grade['single_target_uniprot'],
                  gene_only=grade['gene_only'],cross_platform=by('cross_platform'),
                  multi_aptamer=sum(r['n_candidates']>1 for r in rows),
                  ambiguity_flagged=sum(bool(r['candidate_flags']) for r in rows),ambiguous_unresolved=grade['ambiguous'],
                  unmatched=grade['unmatched'],
                  selected_missing_effect_unit=sum(bool(r['selected_observational_seqid']) and not r['effect_unit_verified'] for r in rows),
                  selected_missing_ci=sum(bool(r['selected_observational_seqid']) and not r['selected_ci_available'] for r in rows),
                  selected_missing_p=sum(bool(r['selected_observational_seqid']) and not r['selected_p_value_available'] for r in rows),
                  source_aptamers_missing_ci=sum(not r['valid_interval'] for r in dataset.records),
                  passes_59_of_98=by('can_pair_with_hermes2')>=59)
    if dataset.availability=='linked_unverified':
        for k in list(coverage)[4:]:
            if k not in {'frozen_denominator','hermes2_testable_denominator','passes_59_of_98'}:
                coverage[k]=''
        coverage['passes_59_of_98']='not_evaluable'
    return coverage


def main():
    instruments,decode=instrument_metadata()
    panels=shah_sets()+njoroge_sets()
    counts=[]; matches=[]
    for ds in panels:
        if ds.availability=='linked_unverified':
            counts.append(count(ds,[]))
        else:
            rows=[match(ds,r,decode) for r in instruments]
            assert len(rows)==117 and len({r['gene'] for r in rows})==117
            counts.append(count(ds,rows))
            matches.extend(rows)
    write(Path('outputs/coverage_summary.csv'),counts)
    write(Path('outputs/protein_mapping.csv'),matches)
    print(*counts,sep='\n')


if __name__=='__main__':
    main()
