import csv
import hashlib
import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scipy.special import log_ndtr

sys.path.insert(0,str(Path('work/c1').resolve()))
from get_remote_outcome import bgzf_text, get_range, indexed_regions
from harmonize import COMPLEMENT, evaluate

WORK = Path('work/final_addendum')
OUT = Path('outputs/final_addendum')
OLD = Path('work/c2/final_lipid')
PAIRS = (('APOC3','TG','30870'),('PCSK9','LDL-C','30780'),
         ('ANGPTL3','TG','30870'),('ANGPTL3','LDL-C','30780'))


def read(path, sep=','):
    with path.open(newline='') as f:
        return list(csv.DictReader(f,delimiter=sep))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fetch(gene,field,coord,source):
    root=WORK/'pan_regions'/f'{gene}_{field}'
    root.mkdir(exist_ok=True,parents=True)
    index=(OLD/field/f'biomarkers-{field}-both_sexes-irnt.tsv.bgz.tbi').read_bytes()
    header=bgzf_text((OLD/field/'0-65536.bgzf').read_bytes()).splitlines()[0]
    assert sha(index)==source['index_sha256']
    chrom=coord['chr37'].removeprefix('chr'); center=int(coord['pos37'])
    left,right=center-500_000,center+500_000
    points={left-1000,right+1000,*range(left-1000,right+1000,8192)}
    intervals,cc,pc,coverage=indexed_regions(index,{chrom:points})
    assert len(coverage)==len(points) and min(coverage.values())>0
    lo,hi=min(x[0] for x in intervals),max(x[1] for x in intervals)
    payload=get_range([source['url']],root,lo,hi)
    count=len(header.split(b'\t')); observed=[]; lines=[]
    for line in bgzf_text(payload).split(b'\n')[1:-1]:
        cols=line.split(b'\t')
        if len(cols)!=count or cols[cc].removeprefix(b'chr')!=chrom.encode() or not cols[pc].isdigit():
            continue
        pos=int(cols[pc]); observed.append(pos)
        if left<=pos<=right:
            lines.append(line)
    assert min(observed)<left and max(observed)>right and len(lines)>1000
    region=b'\n'.join([header,*lines])+b'\n'
    path=root/'region_grch37.tsv'
    path.write_bytes(region)
    audit=dict(gene=gene,phenocode=field,chr37=chrom,frozen_pos37=center,window_grch37=[left,right],
               observed_grch37=[min(observed),max(observed)],regional_rows=len(lines),exact_site_rows=sum(p==center for p in observed),
               source=source['url'],index_sha256=sha(index),byte_range=[lo,hi-1],range_sha256=sha(payload),
               slice_sha256=sha(region),file=str(path))
    print(gene,field,len(lines),'rows before harmonization; exact site',audit['exact_site_rows'],flush=True)
    return audit,path


def estimate(gene,trait,field,lead,coord,audit,path):
    site=[r for r in read(path,'\t') if r['pos']==coord['pos37']]
    assert len(site)==audit['exact_site_rows']
    opts=[dict(ea=r['alt'],oa=r['ref'],beta=r['beta_EUR'],se=r['se_EUR'],eaf=r['af_EUR'])
          for r in site if r['low_confidence_EUR'].lower() in ('false','f')]
    ea,oa=lead['effect_allele'],lead['other_allele']
    if coord['strand']=='-':
        ea,oa=ea.translate(COMPLEMENT),oa.translate(COMPLEMENT)
    status,matched=evaluate(lead,opts,ea,oa,None)
    if site and not opts:
        status='Pan-UKB EUR 低可信或无欧裔统计'
    row=dict(analysis_status='冻结后补充',gene=gene,outcome=trait,pan_field=field,assay=lead['assay'],snp=lead['lead_snp'],
             grch37=coord['chr37']+':'+coord['pos37'],outcome_version='Pan-UKB EUR both sexes IRNT',expected_direction='increase',
             exposure_beta=lead['exposure_beta'],exposure_f=lead['exposure_first_stage_f'],beta_outcome_aligned=None,
             se_outcome=None,beta=None,se=None,ci_low=None,ci_high=None,p=None,neg_log10_p=None,harmonization=status,verdict='不可估计',
             overlap='无共同队列，deCODE 与英国 UKB',slice_file=str(path))
    if matched:
        x,sign,strand,by,sy,af=matched[0]
        bx=float(lead['exposure_beta']); b=by*sign/bx; se=sy/abs(bx)
        logp=math.log(2)+float(log_ndtr(-abs(b/se))); p=math.exp(logp)
        z=1.959963984540054
        row.update(beta_outcome_aligned=by*sign,se_outcome=sy,beta=b,se=se,ci_low=b-z*se,ci_high=b+z*se,
                   p=p if p else None,neg_log10_p=-logp/math.log(10),
                   verdict='方向预期达成' if b>0 and p<.05 else '方向不一致' if b<0 else '精度不足')
    return row


def main():
    coords={r['gene']:r for r in read(WORK/'pan_frozen_coordinates.csv')}
    leads={r['gene']:r for r in read(Path('outputs/c1_stage1_leads.csv'))}
    sources={x['field']:x for x in json.loads((OLD/'lipid_source.json').read_text())['study']}
    with ThreadPoolExecutor(max_workers=4) as pool:
        work=[pool.submit(fetch,g,f,coords[g],sources[f]) for g,t,f in PAIRS]
        audit_rows=[]; results=[]
        for (g,t,f),job in zip(PAIRS,work):
            audit,path=job.result()
            audit_rows.append(audit)
            results.append(estimate(g,t,f,leads[g],coords[g],audit,path))
    hamp={k:None for k in results[0]}
    hamp.update(analysis_status='冻结后补充',gene='HAMP',outcome='血清铁',snp='rs185716928',expected_direction='decrease',
                assay=leads['HAMP']['assay'],exposure_f=leads['HAMP']['exposure_first_stage_f'],
                verdict='数据不可用，不做',overlap='公开 Bell 铁 GWAS 与 deCODE 可能部分重叠')
    results.append(hamp)
    with (OUT/'pan_lipid_reference_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(results[0]));w.writeheader();w.writerows(results)
    (OUT/'pan_lipid_regional_provenance.json').write_text(json.dumps(dict(retrieved='2026-12-04',slices=audit_rows),indent=2)+'\n')
    for r in results:
        print(r['gene'],r['outcome'],r['beta'],r['p'],r['verdict'],flush=True)


if __name__=='__main__':
    main()
