"""Compute separate Wald estimates using the seven already-selected proxies."""
import csv
import gzip
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import NormalDist

import numpy as np

sys.path.insert(0,str(Path('work/freeze_coverage').resolve()))
from proxy_reference import (ROOT as COVERAGE, genotype, source, region_spec, prepare,
                             read, write)
from bgzf_audit import lines_continuous
sys.path.insert(0,str(Path('work/c2').resolve()))
from anchors import ALPHA, POWER, minimum_standard_errors

ROOT=Path('work/postfreeze_estimates')
OUT=Path('outputs')


def direct_marginal(row):
    file=Path('work/p3/cis')/f"{row['platform']}__{row['assay'].replace(':','_')}.tsv.gz"
    if not file.is_file():
        return None
    values=[]
    with gzip.open(file,'rt') as stream:
        for v in csv.DictReader(stream,delimiter='\t'):
            if v['pos_hg38']==row['pos_grch38'] and {v['effect_allele'],v['other_allele']}=={row['ref'],row['alt']}:
                beta=float(v['beta'])
                if math.isfinite(beta) and beta!=0:
                    values.append(beta if v['effect_allele']==row['alt'] else -beta)
    assert len(values)<=1,(row['gene'],file)
    return (values[0],str(file)) if values else None


def eur_genotype(gene,record,annot,row):
    chrom=record['chr_hg38']
    context=source(chrom)
    url,folder,_,header,columns=context
    assert all((folder/f'{lo}-{hi}.bgzf').exists() for lo,hi in region_spec(annot,context))
    positions=list(columns.values())
    lead=(record['pos_hg38'],record['ref_hg38'],record['alt_hg38'])
    proxy=(row['pos_grch38'],row['ref'],row['alt'])
    bases={(p.encode(),a.encode(),b.encode()):(p,a,b) for p,a,b in (lead,proxy)}
    sites=set(p for p,a,b in bases)
    found={}
    for line in lines_continuous(region_spec(annot,context),[url],folder):
        head=line.split(b'\t',8)
        if len(head)!=9 or head[1] not in sites:
            continue
        key=(head[1],head[3],head[4])
        if key not in bases:
            continue
        cols=line.split(b'\t')
        assert len(cols)==len(header)
        found[bases[key]]=genotype(cols,positions)
        if len(found)==2:break
    assert len(found)==2,gene
    lead_dose=found[lead] if record['effect_allele']==lead[2] else 2-found[lead]
    proxy_dose=found[proxy]
    check=np.isfinite(lead_dose)&np.isfinite(proxy_dose)
    x,y=lead_dose[check],proxy_dose[check]
    ld=float(np.corrcoef(x,y)[0,1]); slope=float(np.cov(x,y,ddof=1)[0,1]/np.var(y,ddof=1))
    assert check.sum()==int(row['n_EUR']) and math.isclose(ld,float(row['r_lead_effect_to_proxy_ALT']),abs_tol=1e-12)
    return dict(n_EUR=int(check.sum()),signed_r=ld,r2=ld**2,eur_sd_lead=float(np.std(x,ddof=1)),
                eur_sd_proxy=float(np.std(y,ddof=1)),eur_proxy_regression=slope)


def assemble():
    _,ann,leads=prepare()
    eligible=[r for r in read(OUT/'proxy_coverage_postfreeze.csv') if r['coverage_status']=='覆盖已修复']
    assert len(eligible)==7
    gene_site={r['gene']:r for r in eligible}
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs={gene:pool.submit(eur_genotype,gene,leads[gene],ann[gene],row) for gene,row in gene_site.items()}
        ld={gene:job.result() for gene,job in jobs.items()}
    rows=[]
    z_power=minimum_standard_errors()
    norm=NormalDist()
    q=norm.inv_cdf(1-ALPHA/2)
    for r in eligible:
        gene=r['gene']
        lead=leads[gene]
        stats=ld[gene]
        frozen_beta=float(lead['exposure_beta'])
        direct=direct_marginal(r)
        if direct is None:
            bx=frozen_beta*stats['eur_proxy_regression']
            method='LD 换算近似'
            source='冻结 lead beta × 503 EUR 实测剂量协方差/代理剂量方差'
        else:
            bx,source=direct
            method='同一 assay 的边际 beta'
        assert bx!=0
        by=float(r['outcome_beta_proxy_alt']); sy=float(r['outcome_se'])
        b=by/bx
        se=sy/abs(bx)
        mde=z_power*se
        lo,hi=b-q*se,b+q*se
        hf=r['outcome']=='HERMES2_Pheno1_EUR'
        rows.append(dict(stage='冻结后覆盖补充',gene=gene,outcome=r['outcome'],platform=r['platform'],assay=r['assay'],
                         frozen_lead=r['frozen_lead'],proxy_snp=r['outcome_snp_id'],proxy_pos_grch38=r['pos_grch38'],
                         proxy_effect_allele=r['alt'],original_lead_pqtl_beta=frozen_beta,proxy_pqtl_beta=bx,
                         proxy_pqtl_beta_method=method,proxy_pqtl_beta_source=source,**stats,
                         outcome_beta_proxy_alt=by,outcome_se=sy,beta_wald=b,se_wald=se,ci95_low=lo,ci95_high=hi,
                         p_nominal=2*norm.cdf(-abs(b/se)),mde_absolute=mde,
                         scale='HF log-odds' if hf else 'SD of inverse-normalized LV mass',
                         exposure_unit='per 1 SD of normalized protein abundance',alpha_two_sided=ALPHA,power=POWER,
                         hf_OR=math.exp(b) if hf else '',hf_OR_ci95_low=math.exp(lo) if hf else '',hf_OR_ci95_high=math.exp(hi) if hf else '',
                         hf_mde_OR_up=math.exp(mde) if hf else '',hf_mde_OR_down=math.exp(-mde) if hf else ''))
    assert {r['gene'] for r in rows}==set(gene_site)
    write(OUT/'postfreeze_proxy_wald_mde.csv',rows)
    return rows


def extract_finngen():
    rows=[]
    for r in read(OUT/'mde_table.csv'):
        if r['gene'] not in ('HAMP','CP') or r['outcome']!='FinnGen_R12_I9_HEARTFAIL':
            continue
        b=float(r['empirical_beta']); se=float(r['empirical_se']); mde=float(r['observed_wald_mde_absolute'])
        lo,hi=float(r['empirical_ci_95_low']),float(r['empirical_ci_95_high'])
        assert r['status']=='observed_SE_calibrated' and math.isclose(mde,se*minimum_standard_errors(),rel_tol=1e-12)
        rows.append(dict(stage='替代结局覆盖,不属原分析',gene=r['gene'],lead_snp=r['lead_snp'],platform=r['platform'],
                         assay=r['assay'],outcome=r['outcome'],cases=r['cases_for_planning'],N=r['outcome_N_for_planning'],
                         beta=b,SE=se,ci95_low=lo,ci95_high=hi,OR=math.exp(b),OR_ci95_low=math.exp(lo),OR_ci95_high=math.exp(hi),
                         p_nominal=2*NormalDist().cdf(-abs(b/se)),observed_mde_log_odds=mde,mde_OR_up=math.exp(mde),
                         mde_OR_down=math.exp(-mde),alpha_two_sided=ALPHA,target_power=POWER,status='可估计'))
    assert len(rows)==2
    write(OUT/'hamp_cp_finngen_r12_alternative_coverage.csv',rows)
    return rows


if __name__=='__main__':
    finn=extract_finngen()
    for r in finn: print(r['gene'],r['beta'],r['OR'],r['p_nominal'],r['observed_mde_log_odds'],flush=True)
    for r in assemble(): print(r['gene'],r['outcome'],r['beta_wald'],r['p_nominal'],r['mde_absolute'],r['proxy_pqtl_beta_method'],flush=True)
