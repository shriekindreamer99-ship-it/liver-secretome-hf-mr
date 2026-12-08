"""Extract only APOH and MST1 regions from the verified GRCh37 archive."""
import hashlib
import json
import tarfile
from pathlib import Path

from fetch_marginal import ROOT, NAME, SIZE, MD5

SCHEMA = b'Entrez\tVariant\tCHR\tPOS\tNEA\tEA\tEAF\tBeta\tSE\tPVAL\tN\tStudies\tGeneSymbol\tENSG\tGene_Biotype\n'
TARGETS = {'chr17_marginal_summary_results.tsv':('APOH','ENSG00000091583','350',17,63710580,64710580),
           'chr3_marginal_summary_results.tsv':('MST1','ENSG00000173531','4485',3,49178307,50212297)}
CUTOFF=1e-5


def extract(stream,target):
    gene,ens,entrez,chrom,left,right=target
    header=stream.readline()
    assert header.split()==SCHEMA.split(),header
    total=0; matching=0; n_significant=0; minimum=None; picked=[]; ns=[]; ns_gene=[]
    desired=(b'\t'+ens.encode()+b'\t'); symbol=(b'\t'+gene.encode()+b'\t')
    for line in stream:
        if desired not in line and symbol not in line:
            continue
        fields=line.rstrip().split(b'\t')
        assert len(fields)==15 and int(fields[2])==chrom,fields
        if not (fields[13].decode()==ens or (fields[0].decode()==entrez and fields[12].decode()==gene)):
            continue
        assert fields[0].decode()==entrez and fields[12].decode()==gene and fields[13].decode()==ens,fields
        total+=1
        p=float(fields[9]); n=int(fields[10]); pos=int(fields[3]); ns_gene.append(n)
        if 0<=p<=1 and (minimum is None or p<minimum['p']):
            minimum={'p':p,'variant':fields[1].decode(),'n':n,'chr':chrom,'pos_hg19':pos}
        n_significant+=int(0<=p<=CUTOFF)
        if left<=pos<=right:
            picked.append(line.rstrip(b'\r\n')+b'\n'); matching+=int(0<=p<=CUTOFF); ns.append(n)
    out=ROOT/f'{gene}_broadaway_grch37.tsv'
    with out.open('wb') as f:
        f.write(SCHEMA); f.writelines(picked)
    return dict(gene=gene,chrom=chrom,ens=ens,entrez=entrez,range_grch37=[left,right],
                gene_rows=total,region_rows=len(picked),n_gene_nominal_p_lte_1e_5=n_significant,
                n_region_nominal_p_lte_1e_5=matching,min_gene_p=minimum,
                N_region_bounds=[min(ns),max(ns)] if ns else [],N_gene_bounds=[min(ns_gene),max(ns_gene)] if ns_gene else [],
                regional_sha256=hashlib.sha256(out.read_bytes()).hexdigest())


if __name__=='__main__':
    artifact=ROOT/NAME
    assert artifact.stat().st_size==SIZE
    with artifact.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==MD5
    result={}
    with tarfile.open(artifact,'r|gz') as t:
        for item in t:
            base=Path(item.name).name
            if base not in TARGETS or not item.isfile():
                continue
            assert base not in result
            with t.extractfile(item) as s:
                result[base]=extract(s,TARGETS[base])
            print(base,result[base],flush=True)
    assert set(result)==set(TARGETS)
    (ROOT/'broadaway_extraction.json').write_text(json.dumps(result,indent=2)+'\n')
