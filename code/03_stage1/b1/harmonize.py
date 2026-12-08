import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

root=Path("work/b1")
studies=sys.argv[1:] or ["haas","nafld"]
reference=root/("lvm_hits_"+("_".join(studies))+".tsv")

def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))

def number(value):
    try:
        result=float(value)
        return result if math.isfinite(result) else None
    except (ValueError,TypeError):
        return None

def harmonized_field(row,*keys):
    for key in keys:
        if key in row:
            return row[key]
    raise KeyError((keys,list(row)))

matches=defaultdict(list)
for row in read(reference):
    chr=harmonized_field(row,"hm_chrom","hm_chromosome","chromosome").removeprefix("chr")
    pos=harmonized_field(row,"hm_pos","base_pair_location","position")
    matches[(chr,int(pos))].append(row)

for study in studies:
    pool=read(root/(study+"_leads.tsv"))
    results=[]
    for source in pool:
        r=dict(source,harmonization="not_in_outcome",outcome_ea_raw="",outcome_oa_raw="",
               outcome_beta="",outcome_se="",outcome_p="",outcome_eaf="",
               outcome_rsid="",outcome_n="")
        lookup=matches[(source["chr"],int(source["pos"]))]
        valid=[]
        if lookup:
            r["harmonization"]="allele_mismatch"
        for y in lookup:
            ea=harmonized_field(y,"hm_effect_allele","effect_allele")
            oa=harmonized_field(y,"hm_other_allele","other_allele")
            allele_pair=(source["ea"],source["oa"])
            if allele_pair not in {(ea,oa),(oa,ea)}:
                continue
            sign=1 if allele_pair==(ea,oa) else -1
            bx_af=number(source["eaf"])
            raw_eaf=number(harmonized_field(y,"hm_effect_allele_frequency","effect_allele_frequency"))
            if set(allele_pair) in ({"A","T"},{"C","G"}):
                if bx_af is None or raw_eaf is None or abs(bx_af-0.5)<0.08 or abs(raw_eaf-0.5)<0.08:
                    r["harmonization"]="palindromic_frequency_ambiguous"
                    continue
                same_diff,swap_diff=abs(bx_af-raw_eaf),abs(bx_af-(1-raw_eaf))
                if min(same_diff,swap_diff)>0.15 or abs(same_diff-swap_diff)<0.10:
                    r["harmonization"]="palindromic_frequency_ambiguous"
                    continue
                freq_sign=1 if same_diff<swap_diff else -1
                if freq_sign!=sign:
                    r["harmonization"]="palindromic_frequency_conflicts_with_reference"
                    continue
            by=number(harmonized_field(y,"hm_beta","beta"))
            sy=number(harmonized_field(y,"standard_error","hm_standard_error"))
            if by is None or sy is None or sy<=0:
                r["harmonization"]="missing_outcome_effect_se"
                continue
            valid.append((sign,ea,oa,by,sy,raw_eaf,y))
        if len(valid)==1:
            sign,ea,oa,by,sy,af,y=valid[0]
            r.update(harmonization="retained",outcome_ea_raw=ea,outcome_oa_raw=oa,
                     outcome_beta=by*sign,outcome_se=sy,
                     outcome_p=harmonized_field(y,"p_value","hm_p_value"),
                     outcome_eaf=(af if sign==1 else 1-af) if af is not None else "",
                     outcome_rsid=y.get("hm_rsid",y.get("rsid",y.get("rs_id",""))),outcome_n=y.get("sample_size",y.get("n","")))
        elif len(valid)>1:
            r["harmonization"]="multiple_outcome_rows"
        results.append(r)
    if not results:
        print(study,"no leads; no MR",flush=True)
        continue
    out=root/(study+"_harmonized.tsv")
    with out.open("w",newline="") as f:
        writer=csv.DictWriter(f,list(results[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(results)
    print(study, "retained",sum(r["harmonization"]=="retained" for r in results),"/",len(results),flush=True)
