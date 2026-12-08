"""Recover the alleles for every frozen display row and export deCODE underflows."""
import csv
import gzip
from collections import Counter
from pathlib import Path
import math

from scipy.special import log_ndtr

ROOT=Path('work/fig4a_display')
OUT=Path('outputs/manuscript/main_figures_v3/data/Fig4/data')
PLOT=OUT/'APOH_region.csv'
ORIGINAL=Path('outputs/manuscript/main_figures/Fig4/data/APOH_region.csv')
RAW=Path('private_inputs/decode/8288_27_APOH_b2_Glycoprotein_I.txt.gz')
SOURCES = {
    'deCODE APOH pQTL': Path('work/p3/cis/deCODE__8288_27.tsv.gz'),
    'UKB-PPP APOH pQTL': Path('work/p3/cis/UKB_PPP__APOH_P02749_OID21072_v1.tsv.gz'),
    'HERMES2 HF GWAS': Path('work/c2/apoh_hermes.tsv'),
}
COMPLEMENT=str.maketrans('ACGT','TGCA')
LO,HI=65714658,66714385


def write(path,rows,fields=None):
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'rt',newline='') as stream:
        return list(csv.DictReader(stream,delimiter=',' if path.suffix=='.csv' else '\t'))


def id_norm(rsid):
    return '' if rsid in {'NA','.','nan'} else rsid.strip()


def display_map():
    frozen=read(ORIGINAL)
    shown=read(PLOT)
    assert shown==frozen and len(shown)==21607
    assert (min(int(r['pos_grch38']) for r in shown),max(int(r['pos_grch38']) for r in shown))==(LO,HI)
    assert any(r['rsid']=='rs1801689' and r['pos_grch38']=='66214462' for r in shown)
    ordered=[]
    for track,source in SOURCES.items():
        origin=[r for r in read(source) if LO<=int(r['pos_hg38'])<=HI]
        draw=[(i,r) for i,r in enumerate(shown,1) if r['track']==track]
        for (i,row),same in zip(draw,origin,strict=True):
            assert row['pos_grch38']==same['pos_hg38'],(i,row)
            a,b=(same['A1'],same['A2']) if track.startswith('HERMES') else (same['effect_allele'],same['other_allele'])
            id_native=same.get('#key',same.get('native_id'))
            if same.get('chain_strand')=='-':
                a,b=(v.translate(COMPLEMENT)[::-1] for v in (a,b))
            alleles=tuple(sorted((a,b)))
            assert id_norm(row['rsid'])==id_norm(same.get('rsID',same.get('rsid',''))),(i,row)
            stat=float(same.get('logP',same.get('neg_log10_p')))
            assert float(row['neg_log10_p'])==stat or math.isclose(float(row['neg_log10_p']),stat,rel_tol=1e-13,abs_tol=1e-14),(i,row)
            ordered.append(dict(plot_row=i,track=track,pos_grch38=row['pos_grch38'],rsid=id_norm(row['rsid']),
                                allele1=alleles[0],allele2=alleles[1],native_id=id_native,source_p=same.get('p_native','')))
    assert len(ordered)==21607
    write(ROOT/'display_variant_keys.csv',sorted(ordered,key=lambda row:row['plot_row']))
    print('Track rows:',dict(Counter(r['track'] for r in ordered)))
    print('Unique display positions:',len({r['pos_grch38'] for r in ordered}),
          'unique display coordinate/allele keys:',len({(r['pos_grch38'],r['allele1'],r['allele2']) for r in ordered}))
    return ordered


def underflow(ordered):
    low=[r for r in ordered if r['track']=='deCODE APOH pQTL' and float(r['source_p'])==0]
    assert len({r['native_id'] for r in low})==len(low)
    names={r['native_id'] for r in low}
    found={}
    with gzip.open(RAW,'rt',newline='') as raw:
        header=next(raw).strip().split('\t')
        for line in raw:
            if not line.startswith('chr17\t'):
                continue
            cells=line.rstrip('\n').split('\t')
            if cells[2] in names:
                r=dict(zip(header,cells,strict=True))
                assert r['Name'] not in found
                found[r['Name']]=r
                if len(found)==len(names):
                    break
    assert names==set(found)
    result=[]
    for row in low:
        r=found[row['native_id']]
        assert float(r['Pval'])==0 and r['Pos']==row['pos_grch38'] and id_norm(r['rsids'])==row['rsid']
        assert math.isfinite(float(r['Beta'])) and math.isfinite(float(r['SE'])) and float(r['SE'])>0
        z=float(r['Beta'])/float(r['SE'])
        logp=-(math.log(2)+float(log_ndtr(-abs(z))))/math.log(10)
        assert math.isfinite(logp) and logp>0
        result.append(dict(rsid=row['rsid'],pos_grch38=row['pos_grch38'],beta=r['Beta'],se=r['SE'],z=z,neg_log10_p_from_z=logp))
    write(OUT/'Fig4_decode_underflow.csv',result)
    print('Underflows:',len(result),flush=True)


if __name__=='__main__':
    underflow(display_map())
