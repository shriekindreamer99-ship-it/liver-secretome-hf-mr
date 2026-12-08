"""Join the Broadaway marginal eQTLs to the four locked protein-assay windows."""
import csv
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0,str(Path('work/c2').resolve()))
from prepare_cis_mr import pair_key, COMPLEMENT, read, write

ROOT=Path('work/postfreeze_estimates')
OUT=Path('outputs')
P3=Path('work/p3/cis')


def validated_data(rows, site_field, beta_field, se_field, freq_field, ea_field, oa_field, n_field):
    by_site=defaultdict(set)
    for r in rows:
        ea,other=r[ea_field],r[oa_field]
        if r.get('chain_strand')=='-':
            ea,other=ea.translate(COMPLEMENT),other.translate(COMPLEMENT)
        coord=pair_key(r[site_field],ea,other)
        if coord is None:continue
        try:
            beta,se,af,n=map(float,(r[beta_field],r[se_field],r[freq_field],r[n_field]))
        except ValueError:
            continue
        if not all(math.isfinite(v) for v in (beta,se,af,n)) or not (se>0 and 0<af<1 and n>0):
            continue
        signed=beta if ea==coord[-1] else -beta
        by_site[coord].add((signed,se,min(af,1-af),int(n)))
    return {site:next(iter(rows)) for site,rows in by_site.items() if len(rows)==1}


def exposure(platform,assay):
    with gzip.open(P3/f'{platform}__{assay}.tsv.gz','rt') as data:
        return validated_data(csv.DictReader(data,delimiter='\t'),'pos_hg38','beta','se','source_frequency',
                              'effect_allele','other_allele','n')


def run():
    meta={r['gene']:r for r in json.loads((ROOT/'broadaway_extraction.json').read_text()).values()}
    lead_meta=ROOT/'broadaway_target_lead_metadata.json'
    independent=json.loads(lead_meta.read_text())['targets'] if lead_meta.is_file() else None
    rows=[]; audit=[]
    for r in read(OUT/'c2_cis_iv_availability.csv'):
        gene=r['gene']
        if gene not in meta:
            continue
        info=meta[gene]; platform=r['platform']; assay=r['assay']; center=int(r['pos']); chrom=r['chr']
        e=validated_data(read(ROOT/f'{gene}_broadaway_grch38.tsv','\t'),'pos_hg38','Beta','SE','EAF','EA','NEA','N')
        x=exposure(platform,assay)
        er={s for s in e if abs(s[0]-center)<=500_000}
        xr={s for s in x if abs(s[0]-center)<=500_000}
        both=sorted(er & xr)
        n_author_signals=len(independent[gene]) if independent is not None else ''
        significance=n_author_signals>0 if independent is not None else info['n_gene_nominal_p_lte_1e_5']>0
        significance_basis='author_ST3_independent_signals' if independent is not None else 'marginal_nominal_p_lte_1e_5'
        status=('eligible' if significance and len(both)>=100 else
                'no_eQTL_data' if not info['gene_rows'] else
                'no_significant_eQTL' if not significance else 'insufficient_shared_SNPs')
        audit.append(dict(gene=gene,platform=platform,assay=assay,chr=chrom,radius_bp=500_000,center_grch38=center,
                          gene_eqtl_rows=info['gene_rows'],min_gene_eqtl_p=info['min_gene_p']['p'] if info['min_gene_p'] else '',
                          n_gene_eQTL_p_lte_1e_5=info['n_gene_nominal_p_lte_1e_5'],n_author_ST3_signals=n_author_signals,
                          significance_basis=significance_basis,status=status,
                          n_eqtl_pass_in_window=len(er),n_pqtl_pass_in_window=len(xr),n_shared=len(both)))
        if status!='eligible':continue
        for pos,a,b in both:
            bx,sx,maf_x,n_x=x[pos,a,b]
            be,se,maf_e,n_e=e[pos,a,b]
            rows.append(dict(gene=gene,platform=platform,assay=assay,snp=f'{chrom}:{pos}:{a}:{b}',
                             a1=b,a0=a,pos_grch38=pos,bx=bx,sx=sx,maf_x=maf_x,n_x=n_x,be=be,se=se,
                             maf_e=maf_e,n_e=n_e))
    assert len(audit)==4
    write(ROOT/'broadaway_coloc_audit.csv',audit)
    fields='gene platform assay snp a1 a0 pos_grch38 bx sx maf_x n_x be se maf_e n_e'.split()
    with (ROOT/'broadaway_coloc_input.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rows)
    print(audit,flush=True)


if __name__=='__main__':run()
