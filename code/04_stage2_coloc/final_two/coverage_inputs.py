import csv
import math
import sys
from pathlib import Path

sys.path.insert(0,str(Path('work/p3').resolve()))
from recompute import input_ld

ROOT=Path('work/final_two')
GENES=('APOC3','ITIH4','APOH')
EXTRA=tuple(p for p in (Path('work/c2/ld')).glob('batch*') if p.is_dir())


def read(path,sep=','):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f,delimiter=sep))


def write(path,rows):
    assert rows
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)


def same(r,lead):
    return (r['platform'],r['assay'],r['chr'],r['pos'],r['effect_allele'],r['other_allele'])==(lead['platform'],lead['assay'],lead['chr_hg38'],lead['pos_hg38'],lead['effect_allele'],lead['other_allele'])


def inputs():
    leads={r['gene']:r for r in read('outputs/c1_stage1_leads.csv') if r['gene'] in GENES}
    frozen=[r for r in read('work/candidates.csv') if r['gene'] in ('APOC3','ITIH4')]
    full=[r for r in read('work/p3/eligible.csv') if r['gene']=='APOH']
    ref=input_ld([*frozen,*full],EXTRA)
    rows=[]
    for r in [*frozen,*full]:
        g=r['gene']; lead=leads[g]
        key=(r['chr'],int(r['pos']),*sorted((r['effect_allele'],r['other_allele'])))
        hit=ref.get(key,{}); eaf=r.get('eaf','')
        if not eaf and hit:
            eaf=hit['alt_af'] if r['effect_allele']==hit['alt'] else 1-hit['alt_af']
        f=float(r['f']) if r['f'] else float(r['f_lower_bound'])
        assert f>10 and float(r['mlp'])>-math.log10(5e-8)
        rows.append(dict(gene=g,role='frozen_lead' if same(r,lead) else 'same_assay_cis' if r['assay']==lead['assay'] else 'other_platform_cis',
                         platform=r['platform'],assay=r['assay'],rsid=r['rsid'] or hit.get('rsid',''),chr38=r['chr'],pos38=r['pos'],
                         ea=r['effect_allele'],oa=r['other_allele'],eaf=eaf,bx=r['beta'],sx=r['se'],p_x_log10=r['mlp'],F=f,
                         ref_EUR=bool(hit),evidence=r.get('source_row') or '已归档同 assay 完整 cis 边际统计',r2='',signed_r='',lead_eaf='',proxy_eaf=''))
    for r in read('work/freeze_coverage/proxy_candidates_frozen.csv'):
        g=r['gene']
        if g not in ('APOC3','ITIH4'):
            continue
        lead=leads[g]; assert float(r['r2'])>=.8 and {r['alt'],r['ref']} not in ({'A','T'},{'C','G'})
        rows.append(dict(gene=g,role='proxy_candidate',platform=lead['platform'],assay=lead['assay'],rsid=r['proxy_rsid'],
                         chr38=r['chrom'],pos38=r['pos_grch38'],ea=r['alt'],oa=r['ref'],eaf=r['proxy_alt_af'],bx='',sx='',p_x_log10='',F='',
                         ref_EUR=True,evidence='冻结的 EUR 503 LD 参考候选',r2=r['r2'],signed_r=r['r_lead_effect_to_proxy_ALT'],
                         lead_eaf=r['lead_effect_af'],proxy_eaf=r['proxy_alt_af']))
    pub=ROOT/'published_fenland_instruments.csv'
    if pub.is_file():
        for x in read(pub):
            rows.append(dict(gene=x['gene'],role='Fenland_original',platform='Fenland',assay=x['assay'],rsid=x['rsid'],
                             chr38=x['chr38'],pos38=x['pos38'],ea=x['ea'],oa=x['oa'],eaf=x['eaf'],bx=x['bx'],sx=x['sx'],p_x_log10='',F='',
                             ref_EUR='',evidence=x['evidence'],r2='',signed_r='',lead_eaf='',proxy_eaf=''))
    assert sum(r['role']=='frozen_lead' for r in rows)==3
    assert len({(r['gene'],r['role'],r['assay'],r['chr38'],r['pos38'],r['ea'],r['oa']) for r in rows})==len(rows)
    for g in GENES:
        n=len([r for r in rows if r['gene']==g]);print(g,n,'rows submitted for HF coverage audit')
    write(ROOT/'coverage_requests.csv',rows)


if __name__=='__main__':inputs()
