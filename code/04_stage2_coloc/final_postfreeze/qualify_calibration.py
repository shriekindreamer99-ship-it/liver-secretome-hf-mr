import csv
import math
import re
import zipfile
from pathlib import Path
from statistics import NormalDist

from openpyxl import load_workbook

SOURCE = Path('private_inputs/exposure_sources')
DEST = Path('work/final_postfreeze')
CANDIDATES = ('TNFSF12','DLL1','ENPEP','TNXB','NAE1','SIRPA','MAPK3')


def sheet(book,name,row):
    it=book[name].iter_rows(min_row=row,values_only=True)
    names=[''.join(str(x).split()) for x in next(it)]
    for i,r in enumerate(it,row+1):
        yield i,dict(zip(names,r))


def add(rows,gene,bounds,platform,assay,snp,chrom,pos,ea,oa,beta,logp,se,eaf,origin):
    ch,low,high=bounds[gene]
    if str(chrom)!=ch or pos is None or not low-10**6<=int(pos)<=high+10**6 or logp is None or beta is None:
        return
    if not float(logp)>-math.log10(5e-8) or ea not in 'ACGT' or oa not in 'ACGT' or ea==oa:
        return
    f=(float(beta)/float(se))**2 if se else NormalDist().inv_cdf(.5*10.**-min(float(logp),300))**2
    if f <=10:
        return
    rows.append(dict(gene=gene,platform=platform,assay=assay,lead_snp=snp,chr_hg38=chrom,pos_hg38=pos,ea=ea,oa=oa,
                     exposure_beta=beta,exposure_se=se,eaf=eaf,mlog10p=logp,F=f,source_row=origin,
                     palindromic={ea,oa} in ({'A','T'},{'C','G'})))


def main():
    with zipfile.ZipFile('work/hpa26.tsv.zip') as zipfile_:
        hpa={r['Gene']:r for r in csv.DictReader((v.decode() for v in zipfile_.open('proteinatlas.tsv')),delimiter='\t') if r['Gene'] in CANDIDATES}
    bounds={g:(r['Chromosome'],*map(int,r['Position'].split('-'))) for g,r in hpa.items()}
    rows=[]
    decode=load_workbook(SOURCE/'decode2.xlsx',read_only=True,data_only=True)
    d={r['SeqId']:r['Gene'] for _,r in sheet(decode,'ST01',3) if r['Gene'] in hpa and r['Includedinanalysis']=='Yes' and r['Ensembl.Gene.ID']==hpa[r['Gene']]['Ensembl']}
    for index,r in sheet(decode,'ST02',3):
        if (g:=d.get(r['SeqId'])) is not None:
            add(rows,g,bounds,'deCODE',r['SeqId'],r['variant'],r['chr(var.)'],r['pos(var.)'],r['Amin'],r['Amaj'],
                r['beta(unadj.)'],r['-Log10(P)(unadj.)'],None,float(r['MAF(%)'])/100,f'ST02:{index}')
    ukb=load_workbook(SOURCE/'sun2.xlsx',read_only=True,data_only=True)
    u={r['UKBPPPProteinID']:r['Genesymbol'] for _,r in sheet(ukb,'ST3',3) if r['Genesymbol'] in hpa and r['UniProt']==hpa[r['Genesymbol']]['Uniprot']}
    for index,r in sheet(ukb,'ST9',5):
        if (g:=u.get(r['UKBPPPProteinID'])) is not None:
            _,_,a0,a1,_,_=r['VariantID(CHROM:GENPOS(hg37):A0:A1:imp:v1)'].split(':')
            add(rows,g,bounds,'UKB_PPP',r['UKBPPPProteinID'],r['rsID'],r['CHROM'],r['GENPOS(hg38)'],a1,a0,
                r['BETA(discovery,wrt.A1)'],r['log10(p)(discovery)'],r['SE(discovery)'],r['A1FREQ(discovery)'],f'ST9:{index}')
    with (DEST/'b4_exposure_prescreen.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0])); w.writeheader();w.writerows(rows)
    for g in CANDIDATES:
        regional=[r for r in rows if r['gene']==g]
        best=sorted(regional,key=lambda r:(-r['mlog10p'],r['platform'],r['assay'],r['pos_hg38']))[:3]
        print(g,len(regional),[(r['platform'],r['assay'],r['lead_snp'],r['mlog10p'],r['palindromic']) for r in best],flush=True)


if __name__=='__main__':main()
