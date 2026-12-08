import csv
import sys
from pathlib import Path
from functools import lru_cache

import numpy as np

root=Path("work/b1")
status_fields=("variant_key","ld_reference","eur_eaf","lead","clumped_by","max_local_r2")
config={"haas":"haas_hg38.tsv","nafld":"nafld_hg38.tsv"}
study=sys.argv[1]
with (root/config[study]).open() as f:
    records=list(csv.DictReader(f,delimiter="\t"))
if not records:
    raise SystemExit("No significant variants in scanned data; scanner should preserve output schema")
with Path("work/onekg_panel").open() as f:
    ancestry={r["sample"]:r["pop"] for r in csv.DictReader(f,delimiter="\t") if r["super_pop"]=="EUR"}
samples=sorted(ancestry)
fin=[i for i,s in enumerate(samples) if ancestry[s]=="FIN"]
assert len(samples)==503 and len(fin)==99

def key(c,p,a,b):
    return (str(c).removeprefix("chr"),int(p),*sorted((a,b)))

def dose(v):
    if "." in v:
        return np.nan
    return int(v)*2 if len(v)==1 else v.count("1")

ref={}
for chrom in sorted(set(r["chr"] for r in records)):
    file=root/"ld"/study/f"chr{chrom}.eur.vcf"
    assert file.exists(),file
    with file.open() as f:
        hdr=next(f).rstrip("\n").split("\t")
        assert set(hdr[9:])==set(samples)
        order=[hdr.index(s) for s in samples]
        for ln in f:
            vals=ln.rstrip("\n").split("\t")
            x=key(vals[0],vals[1],vals[3],vals[4])
            ds=np.array([dose(vals[i]) for i in order])
            if x in ref:
                assert np.array_equal(ds,ref[x][1],equal_nan=True)
            ref[x]=(vals[4],ds)

for r in records:
    k=key(r["chr"],r["pos"],r["ea"],r["oa"])
    r["variant_key"]=":".join(str(x) for x in k)
    r["ld_reference"]="unmatched"
    r["eur_eaf"]=""
    r["lead"]=False
    r["clumped_by"]=""
    r["max_local_r2"]=""
    r["f_marginal"]=(float(r["beta"])/float(r["se"]))**2
    if k in ref:
        alt,gt=ref[k]
        e=gt if alt==r["ea"] else 2-gt
        if np.sum(np.isfinite(e))>1:
            r["eur_eaf"]=float(np.nanmean(e)/2)
            r["ld_reference"]="matched" if np.nanmax(e)>np.nanmin(e) else "monomorphic"

def dosages(r):
    alt,gt=ref[key(r["chr"],r["pos"],r["ea"],r["oa"])]
    return gt if alt==r["ea"] else 2-gt

def corr(x,y):
    good=np.isfinite(x)&np.isfinite(y)
    x,y=x[good],y[good]
    if len(x)<3 or np.ptp(x)==0 or np.ptp(y)==0:
        return np.nan
    return float(np.corrcoef(x,y)[0,1])

def nearby(r,s):
    return r["chr"]==s["chr"] and abs(int(r["pos"])-int(s["pos"]))<=10_000_000

@lru_cache(maxsize=None)
def r_for(i,j):
    return corr(dosages(records[i]),dosages(records[j]))

ordered=sorted(range(len(records)),key=lambda i:(-float(records[i]["logp"]),records[i]["chr"],int(records[i]["pos"]),records[i]["variant_key"]))
selected=[]
for i in ordered:
    r=records[i]
    if r["ld_reference"]!="matched":
        continue
    local=[(s,r_for(i,s)) for s in selected if nearby(r,records[s])]
    if any(not np.isfinite(c) for _,c in local):
        r["ld_reference"]="correlation_undefined"
        continue
    mx=max((c*c for _,c in local),default=0)
    r["max_local_r2"]=mx
    if mx>=0.001:
        r["clumped_by"]=records[max(local,key=lambda x:x[1]**2)[0]]["variant_key"]
        continue
    r["lead"]=True
    selected.append(i)

def write(file,rows,fields):
    with (root/file).open("w",newline="") as f:
        writer=csv.DictWriter(f,fields,delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

fields=list(records[0])
lead=[records[i] for i in selected]
write(study+"_exposure_audit.tsv",records,fields)
write(study+"_leads.tsv",lead,fields)
matrix_fields=["id1","id2","r_eur","r_fin"]
entries=[]
for i,a in enumerate(lead):
    x=dosages(a)
    for j,b in enumerate(lead):
        y=dosages(b)
        val_e=1 if i==j else corr(x,y) if nearby(a,b) else 0
        val_f=1 if i==j and np.nanmax(x[fin])>np.nanmin(x[fin]) else corr(x[fin],y[fin]) if nearby(a,b) else 0
        if i==j and val_f!=1:
            val_f=np.nan
        entries.append(dict(id1=a["variant_key"],id2=b["variant_key"],
                            r_eur=val_e,r_fin=val_f))
        if i!=j:
            assert val_e**2<0.001, (study,a,b,val_e)
write(study+"_ld_pairs.tsv",entries,matrix_fields)
print(study,len(records),"tested variants",len(selected),"LD-clumped leads",len(set(r["chr"] for r in lead)),"chromosomes",flush=True)
