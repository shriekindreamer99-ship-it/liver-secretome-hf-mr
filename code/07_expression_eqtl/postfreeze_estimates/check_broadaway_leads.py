"""Read the author eGene index and retain metadata for the two requested genes."""
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT=Path('work/postfreeze_estimates')
SOURCE='ftp://mohlkeanon:/Liver_eQTL_Meta_Leads_ST3_20240530.tsv'
TARGETS={'APOH':('350','ENSG00000091583'),'MST1':('4485','ENSG00000173531')}


if __name__=='__main__':
    info=subprocess.run(['curl','-fsSI','--max-time','20',SOURCE],check=True,capture_output=True,text=True).stdout
    match=re.search(r'^Content-Length:\s*(\d+)\s*$',info,re.M|re.I)
    assert match,info
    declared=int(match[1])
    proc=subprocess.Popen(['curl','-fsS','--max-time','600',SOURCE],stdout=subprocess.PIPE)
    hash_=hashlib.sha256(); names=None; selected={g:[] for g in TARGETS}; n=0; b=0
    assert proc.stdout is not None
    for raw in proc.stdout:
        hash_.update(raw);b+=len(raw)
        line=raw.decode('utf-8-sig').strip('\r\n')
        if names is None:
            names=line.split('\t'); print('author ST3 columns',names,flush=True); continue
        if not line:continue
        d=dict(zip(names,next(csv.reader([line],delimiter='\t')))); n+=1
        for g,(entrez,ens) in TARGETS.items():
            if any(v in {g,ens} for v in d.values()) or any(v==entrez for k,v in d.items() if 'entre' in k.lower()):
                selected[g].append(d)
    assert proc.wait()==0 and b==declared and n>=6500,(b,declared,n)
    package=dict(name='Liver_eQTL_Meta_Leads_ST3_20240530.tsv',size=b,records=n,
                 SHA256=hash_.hexdigest(),headers=names,targets=selected)
    (ROOT/'broadaway_target_lead_metadata.json').write_text(json.dumps(package,indent=2)+'\n')
    print('Index rows',n,'verified target matches',{g:len(v) for g,v in selected.items()},flush=True)
