"""Enumerate outcome-blind LD proxy candidates in the frozen cis windows."""
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

for folder in ('work','work/c1','work/p3'):
    sys.path.insert(0,str(Path(folder).resolve()))
from fetch_ld import base, bgzf_text, eur, merge
from get_remote_outcome import get_range,indexed_regions
from harmonize import PALINDROMES
from recompute import input_ld
from bgzf_audit import interval_gaps, lines_continuous

ROOT=Path('work/freeze_coverage')
OUT=Path('outputs')
BASES={b'A',b'C',b'G',b'T'}
CODE={b'0':0,b'1':2,b'0|0':0,b'0|1':1,b'1|0':1,b'1|1':2,
      b'0/0':0,b'0/1':1,b'1/0':1,b'1/1':2}


def read(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def write(path,rows,fields=None):
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fields or list(rows[0])); writer.writeheader(); writer.writerows(rows)


def window(row):
    return max(1,int(row['gene_start_hg38'])-1_000_000), int(row['gene_end_hg38'])+1_000_000


def prepare():
    leads=OUT/'c1_stage1_leads.csv'
    assert hashlib.sha256(leads.read_bytes()).hexdigest()=='cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030'
    missing=[r for r in read(OUT/'mde_frozen117_standardized.csv') if not r['mde_absolute']]
    assert len(missing)==27 and all(r['lead_snp'] for r in missing)
    genes={r['gene'] for r in missing}
    annotations={r['gene']:r for r in read(OUT/'list_locked.csv') if r['gene'] in genes}
    records={r['gene']:r for r in read(leads) if r['gene'] in genes}
    assert len(annotations)==len(records)==21
    return missing,annotations,records


def coordinates(row):
    return row['chr_hg38'], int(row['pos_hg38']), row['ref_hg38'], row['alt_hg38']


def source(chrom):
    suffix='.v2' if chrom=='X' else ''
    file=f'1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel{suffix}.vcf.gz'
    url=base+file
    folder=ROOT/'ranges'/chrom
    folder.mkdir(parents=True,exist_ok=True)
    index=(Path('work/ld')/f'chr{chrom}.vcf.gz.tbi').read_bytes()
    raw=get_range([url],folder,0,131072)
    header=next(line.decode().split('\t') for line in bgzf_text(raw).splitlines() if line.startswith(b'#CHROM\t'))
    observed=[(j,s) for j,s in enumerate(header[9:],9) if s in eur]
    assert len(observed)==503 and {s for j,s in observed}==eur
    return url,folder,index,header,dict((s,j) for j,s in observed)


def genotype(line, cols_to_keep):
    return np.fromiter((CODE.get(line[i],np.nan) for i in cols_to_keep), dtype=float, count=503)


def correlations(x,y):
    good=np.isfinite(x)&np.isfinite(y)
    n=int(good.sum())
    if n<3:
        return n,0.0
    u=x[good]; v=y[good]
    u-=u.mean(); v-=v.mean()
    scale=np.linalg.norm(u)*np.linalg.norm(v)
    return n,float(np.clip(np.dot(u,v)/scale,-1,1)) if scale else 0.0


def region_spec(annotation,context):
    chrom=annotation['chr_hg38']
    low,high=window(annotation)
    index=context[2]
    bins={low-300,high+300,*range(low-300,high+301,8192)}
    spans=merge(indexed_regions(index,{chrom:bins})[0])
    return spans


def study(gene,annotation,lead,context,sparse_lead):
    chrom,pos,ref,alt=coordinates(lead)
    low,high=window(annotation)
    assert low<=pos<=high and chrom==annotation['chr_hg38']
    url,folder,index,header,sample_columns=context
    spans=region_spec(annotation,context)
    prefix=f'chr{chrom}\t'.encode()
    positions=list(sample_columns.values())
    first,last=None,None
    seen=set(); result=[]; found_anchor=False; monomorphic=False
    assert sparse_lead is not None, gene
    anchor=np.asarray(sparse_lead['dose'],dtype=float)
    a=2-anchor if lead['effect_allele']==ref else anchor
    for line in lines_continuous(spans,[url],folder):
        if not line.startswith(prefix) or line.count(b'\t')!=len(header)-1:
            continue
        head=line.split(b'\t',8)
        p=int(head[1]); first=p if first is None else first; last=p
        if not (low<=p<=high and head[3] in BASES and head[4] in BASES and head[3]!=head[4]):
            continue
        ref1,alt1,rs=head[3].decode(),head[4].decode(),head[2].decode()
        site=(p,ref1,alt1)
        assert site not in seen, (gene,site)
        seen.add(site)
        if site==(pos,ref,alt):
            dosage=genotype(line.split(b'\t'),positions)
            assert np.array_equal(dosage,anchor,equal_nan=True),gene
            found_anchor=True
            monomorphic=not np.nanstd(dosage)>0
        if p==pos or frozenset((ref1,alt1)) in PALINDROMES:
            continue
        dosage=genotype(line.split(b'\t'),positions)
        n,signed=correlations(a,dosage)
        r2=signed*signed
        if r2>=.8:
            result.append(dict(gene=gene,chrom=chrom,pos_grch38=p,ref=ref1,alt=alt1,proxy_rsid=rs,
                               r2=r2,r_lead_effect_to_proxy_ALT=signed,n_EUR=n,
                               lead_effect_af=float(np.nanmean(a))/2,proxy_alt_af=float(np.nanmean(dosage))/2,
                               dist_bp=abs(p-pos)))
    assert first is not None and first<=low and last>=high,(gene,first,last)
    assert found_anchor,(gene,'lead missing from continuous source despite exact local hit')
    origin=dict(gene=gene,chrom=chrom,cis_start_grch38=low,cis_end_grch38=high,
                frozen_lead=lead['lead_snp'],lead_pos_grch38=pos,lead_ref=ref,lead_alt=alt,
                lead_exposure_effect_allele=lead['effect_allele'],regional_biallelic_snvs=len(seen),
                reference_nearest_lower=first,reference_nearest_upper=last,
                reference_url=url,reference_index_sha256=hashlib.sha256(index).hexdigest())
    result.sort(key=lambda r:(-round(r['r2'],14),r['dist_bp'],r['pos_grch38'],r['ref'],r['alt']))
    for i,r in enumerate(result,1):r['eur_rank']=i
    print(gene,len(seen),len(result),flush=True)
    return dict(origin,reference_status='frozen_lead_monomorphic' if monomorphic else 'complete',
                qualifying_candidates=len(result),coverage_contiguous=True),result


if __name__=='__main__':
    missing,annotations,records=prepare()
    keys=[dict(chr=r['chr_hg38'],pos=r['pos_hg38'],effect_allele=r['effect_allele'],
               other_allele=r['other_allele']) for r in records.values()]
    sparse=input_ld(keys)
    chromosomes=sorted({v['chr_hg38'] for v in records.values()})
    with ThreadPoolExecutor(max_workers=10) as pool:
        sources=dict(zip(chromosomes,pool.map(source,chromosomes)))
    gaps=set()
    for gene,record in records.items():
        u,folder,*_=sources[record['chr_hg38']]
        spans=region_spec(annotations[gene],sources[record['chr_hg38']])
        for lo,hi in interval_gaps(spans,[u],folder):
            gaps.add((u,folder,lo,hi))
    print(len(gaps),'inter-block corrections',sum(hi-lo for _,_,lo,hi in gaps),flush=True)
    with ThreadPoolExecutor(max_workers=16) as pool:
        for payload in pool.map(lambda x:get_range([x[0]],x[1],x[2],x[3]), sorted(gaps)):
            pass
    with ThreadPoolExecutor(max_workers=4) as locus_pool:
        jobs={g:locus_pool.submit(study,g,annotations[g],r,sources[r['chr_hg38']],
               sparse.get((r['chr_hg38'],int(r['pos_hg38']),*sorted((r['ref_hg38'],r['alt_hg38']))))) for g,r in records.items()}
        audits,candidates=[],[]
        errors={}
        for g,f in jobs.items():
            try:
                audit,rows=f.result();audits.append(audit);candidates.extend(rows)
            except Exception as e:
                errors[g]=repr(e);print('ERROR',g,repr(e),flush=True)
    (ROOT/'ld_errors.json').write_text(json.dumps(errors,indent=2)+'\n')
    if audits:write(ROOT/'proxy_reference_audit.csv',audits)
    if candidates:write(ROOT/'proxy_candidates_frozen.csv',candidates)
    assert not errors, errors
