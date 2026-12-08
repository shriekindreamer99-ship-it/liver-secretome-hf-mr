import csv
import hashlib
import json
import re
import sys
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0,str(Path('work/postfreeze_estimates').resolve()))
from prepare_broadaway_coloc import exposure, validated_data
from download_isolated import FILE, MD5, SIZE

ROOT=Path('work/final_two')
POST=Path('work/postfreeze_estimates')
SCHEMA=('GeneSymbol Entrez SignalLead Variant NEA EA EAF Beta SE PVAL N Studies ENSG Gene_Biotype').split()


def source_signals():
    leads=json.loads((POST/'broadaway_target_lead_metadata.json').read_text())['targets']['MST1']
    assert len(leads)==3 and len({r['Variant'] for r in leads})==3
    return leads


def canonical(v):
    c,p,a,b=v.strip().split('_')
    return c.removeprefix('chr'),int(p),*sorted((a,b))


def extract():
    archive=ROOT/FILE
    assert archive.stat().st_size==SIZE
    with archive.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==MD5
    expected={canonical(r['Variant']):r for r in source_signals()}
    records=[]; counts=Counter(); seen_labels=set(); members=[]
    with tarfile.open(archive,'r|gz') as stream:
        for member in stream:
            if not member.isfile() or not re.search(r'(^|/)chr3(?:[^0-9]|$)',member.name,re.I):
                continue
            with stream.extractfile(member) as f:
                names=['Beta' if k=='BETA' else k for k in f.readline().decode('utf-8-sig').strip().split()]
                assert set(SCHEMA)<=set(names),(member.name,names)
                for binary in f:
                    if b'\tMST1\t' not in b'\t'+binary or b'ENSG00000173531' not in binary:
                        continue
                    row=dict(zip(names,binary.decode().rstrip('\r\n').split('\t'),strict=True))
                    assert row['GeneSymbol']=='MST1' and row['Entrez']=='4485' and row['ENSG']=='ENSG00000173531',row
                    seen_labels.add(row['SignalLead']); label=canonical(row['SignalLead'])
                    if label not in expected:
                        raise ValueError(f"Unexpected MST1 isolated signal identifier {row['SignalLead']}")
                    g=expected[label]; c,p,a,b=canonical(row['Variant'])
                    assert c=='3' and (a,b)==tuple(sorted((row['NEA'],row['EA'])))
                    records.append(dict(signal=g['Signal'],lead_rsid=g['rsid'],chr=c,pos37=p,**row))
                    counts[g['Signal']]+=1
            members.append(member.name)
    assert len(members)>=1 and records and len(seen_labels)==3 and set(counts)=={x['Signal'] for x in expected.values()},(members,counts)
    out=ROOT/'mst1_isolated_grch37.tsv'
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,list(records[0]),delimiter='\t');w.writeheader();w.writerows(records)
    data=dict(archive=str(archive),release='Zenodo 20433104 v2',archive_md5=MD5,chr3_members=members,
              mst1_signals=dict(counts),target_file=str(out),target_sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    (ROOT/'mst1_isolated_extract.json').write_text(json.dumps(data,indent=2)+'\n')
    print(members,dict(counts),'total isolated MST1 rows',flush=True)


def align():
    with (ROOT/'mst1_isolated_grch38.tsv').open(newline='') as f:
        raw=list(csv.DictReader(f,delimiter='\t'))
    by_signal=defaultdict(list)
    for row in raw:by_signal[row['signal']].append(row)
    with Path('outputs/c2_cis_iv_availability.csv').open(newline='') as f:
        assays=[r for r in csv.DictReader(f) if r['gene']=='MST1']
    assert len(assays)==2
    inputs=[]; audits=[]
    for r in assays:
        p,a=r['platform'],r['assay']; center=int(r['pos']); x=exposure(p,a)
        assert x
        for lead in source_signals():
            label=lead['Signal']; eqtl=validated_data(by_signal[label],'pos_hg38','Beta','SE','EAF','EA','NEA','N')
            usable={k for k in eqtl if abs(k[0]-center)<=500_000}
            common=sorted(usable & x.keys())
            tests=set()
            for pos,a0,a1 in common:
                bx,sx,maf_x,n_x=x[pos,a0,a1]; be,se,maf_e,n_e=eqtl[pos,a0,a1]
                variant=f'3:{pos}:{a0}:{a1}'
                assert variant not in tests
                tests.add(variant)
                inputs.append(dict(signal=label,platform=p,assay=a,snp=variant,pos_grch38=pos,ea=a1,oa=a0,
                                   bx=bx,sx=sx,maf_x=maf_x,n_x=n_x,be=be,se=se,maf_e=maf_e,n_e=n_e))
            audits.append(dict(signal=label,lead_rsid=lead['rsid'],lead_grch37=lead['Variant'],published_stepwise_p=lead['Stepwise_Pvalue'],
                               platform=p,assay=a,center_grch38=center,eqtl_lifted_rows=len(by_signal[label]),
                               eqtl_unique_in_window=len(usable),pqtl_unique_in_window=sum(abs(k[0]-center)<=500_000 for k in x),
                               n_shared=len(tests),matched_N_min=min((eqtl[k][3] for k in common),default=''),
                               matched_N_max=max((eqtl[k][3] for k in common),default='')))
    assert len(audits)==6 and inputs
    for filename,rows in [('mst1_conditional_input.csv',inputs),('mst1_conditional_coverage.csv',audits)]:
        with (ROOT/filename).open('w',newline='') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print([(r['signal'],r['platform'],r['n_shared']) for r in audits],flush=True)


if __name__=='__main__':
    {'extract':extract,'align':align}[sys.argv[1]]()
