import csv
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path("work/c1").resolve()))
from harmonize import COMPLEMENT, evaluate, valid_freq
sys.path.insert(0, str(Path("work/p3").resolve()))
from recompute import first_n, input_ld, ranked, snp_id

ROOT, P3 = Path("work/c2"), Path("work/p3")
TARGETS = {
    "APOH": ("17", {"deCODE": "8288_27", "UKB_PPP": "APOH_P02749_OID21072_v1"}, P3/"eligible.csv"),
    "AGT": ("1", {"deCODE": "3484_60"}, ROOT/"agt_eligible.csv"),
}
for index in sorted(ROOT.glob("batch*_extract.json")):
    for assay_row in json.loads(index.read_text()):
        symbol = assay_row["gene"]
        if symbol not in TARGETS or TARGETS[symbol][2] != index.with_name(index.name.replace("_extract.json","_eligible.csv")):
            TARGETS[symbol] = (assay_row["chr"],{},index.with_name(index.name.replace("_extract.json","_eligible.csv")))
        TARGETS[symbol][1][assay_row["platform"]] = assay_row["assay"].replace(":","_")


def read(path, sep=","):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def write(path, rows):
    assert rows
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def pair_key(pos, ea, oa):
    return (int(pos), *sorted((ea, oa))) if ea != oa and len(ea) == len(oa) == 1 and all(a in "ACGT" for a in (ea,oa)) else None


def regional(gene, target):
    sites = defaultdict(list)
    for r in read(ROOT/f"{gene.lower()}_{target}.tsv", "\t"):
        if target == "lv_mass":
            pos, ea, oa, beta, se, af, n = (r[k] for k in ("base_pair_location", "effect_allele",
                                                           "other_allele", "beta", "standard_error",
                                                           "effect_allele_frequency", "n"))
            cases = ""
        elif target == "hermes":
            pos, ea, oa, beta, se, af, n, cases = (r[k] for k in ("pos_hg38","A1","A2","A1_beta","se","A1_freq","N_total","N_case"))
            if r["chain_strand"] == "-":
                ea, oa = ea.translate(COMPLEMENT), oa.translate(COMPLEMENT)
        else:
            pos, ea, oa, beta, se, af = (r[k] for k in ("pos","alt","ref","beta","sebeta","af_alt"))
            n, cases = "500348", "37653"
        record = dict(ea=ea, oa=oa, beta=beta, se=se, eaf=af, n=n, cases=cases)
        sites[int(pos)].append(record)
    return sites


def full_exposure(platform, assay):
    rows = defaultdict(list)
    with gzip.open(P3/"cis"/f"{platform}__{assay}.tsv.gz", "rt") as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            key = pair_key(r["pos_hg38"], r["effect_allele"], r["other_allele"])
            if not key:
                continue
            try:
                beta, se, af = map(float,(r["beta"],r["se"],r["source_frequency"]))
                n = int(r["n"])
            except ValueError:
                continue
            if math.isfinite(beta) and math.isfinite(se) and se>0 and 0<af<1 and n>0:
                rows[key].append((beta, se, min(af,1-af), n))
    return {k:x[0] for k,x in rows.items() if len(x)==1}


def matrix(candidates, ref, threshold):
    effect_doses = []
    for r in candidates:
        a = ref[r["key"]]
        dose = a["dose"]
        effect_doses.append(dose if r["effect_allele"] == a["alt"] else 2-dose)
    x = np.array(effect_doses)
    cor = np.corrcoef(x[:,np.isfinite(x).all(axis=0)]) if len(candidates)>1 else np.ones((1,1))
    if len(candidates)>1:
        assert np.max((cor-np.eye(len(candidates)))**2) < threshold
    return cor


def regional_pairs(chrom, platform, assay, center, exp, sites):
    rows = []
    for endpoint, endpoint_sites in sites.items():
        for k,(bx,sx,maf,n) in exp.items():
            pos, a, b = k
            if abs(pos-center)>500000:
                continue
            candidates = [r for r in endpoint_sites[pos] if pair_key(pos,r["ea"],r["oa"])==k]
            if len(candidates)!=1:
                continue
            y = candidates[0]
            try:
                by, sy, af = float(y["beta"]), float(y["se"]), valid_freq(y["eaf"])
            except (TypeError,ValueError):
                continue
            if math.isfinite(by) and math.isfinite(sy) and sy>0 and af and af<1:
                rows.append(dict(platform=platform,assay=assay,outcome=endpoint,center=center,pos=pos,snp=f"{chrom}:{pos}:{a}:{b}",
                                 bx=bx,sx=sx,maf_x=maf,n_x=n,by=by,sy=sy,maf_y=min(af,1-af),
                                 n_y=y["n"],cases_y=y["cases"]))
    return rows


def rank_key(r):
    p = float(r["mlp"])
    return (-p, -float(r["f"]) if math.isinf(p) else 0, int(r["pos"]))


def coloc_only(gene):
    chrom, cis, source = TARGETS[gene]
    eligible = [r for r in read(source) if r["gene"]==gene]
    sites = {y:regional(gene,y) for y in ("lv_mass","hermes","finngen")}
    centers, rows = [], []
    for platform, assay in cis.items():
        leading = min((r for r in eligible if r["platform"]==platform), key=rank_key)
        pos = int(leading["pos"])
        centers.append(dict(gene=gene,platform=platform,assay=assay,pos=pos))
        rows.extend(regional_pairs(chrom,platform,assay,pos,full_exposure(platform,assay),sites))
    write(ROOT/f"{gene.lower()}_exposure_coloc_centers.csv",centers)
    write(ROOT/f"{gene.lower()}_coloc_input.csv",rows)


def prep(gene):
    chrom, cis, candidates_path = TARGETS[gene]
    eligible = [r for r in read(candidates_path) if r["gene"]==gene]
    ref = input_ld(eligible, sorted((ROOT/"ld").glob("batch*")))
    frozen = next(r for r in read(Path("outputs/c1_stage1_leads.csv")) if r["gene"]==gene)
    region = next(r for r in read(Path("outputs/list_locked.csv")) if r["gene"]==gene)
    expected = {}
    for r in read(Path("outputs/iv_availability_v2.csv")):
        if r["gene"]==gene and r["full_cis_status"]=="complete" and r["n_iv_r2_lt_0_1"] and r["n_iv_r2_lt_0_001"]:
            expected.update({(r["platform"],"broad"):int(r["n_iv_r2_lt_0_1"]),
                             (r["platform"],"strict"):int(r["n_iv_r2_lt_0_001"])})
    outcomes = ("lv_mass","hermes","finngen")
    sites = {o: regional(gene, o) for o in outcomes}
    instrument_rows, coloc_rows, lead_rows = [], [], []
    for platform, assay in cis.items():
        assay_eligible = [r for r in eligible if r["platform"]==platform]
        ranked_vars = []
        seen = set()
        prioritized = ranked(assay_eligible, ref)
        has_saturated_p = any(math.isinf(float(r["mlp"])) for r in prioritized)
        if has_saturated_p:
            # Saturated P values all print as zero. Their Wald statistic still orders them.
            prioritized.sort(key=rank_key)
        for r in prioritized:
            if r["pos"] not in seen:
                ranked_vars.append(r)
                seen.add(r["pos"])
        exp = full_exposure(platform, assay)
        low,high = int(region["gene_start_hg38"])-1_000_000,int(region["gene_end_hg38"])+1_000_000
        if ranked_vars:
            lead = ranked_vars[0]
            a = ref[lead["key"]]
            lead_info = dict(pos=int(lead["pos"]),lead_snp=snp_id(lead,ref),ref=a["ref"],alt=a["alt"],
                             lead_beta=lead["beta"],lead_se=lead["se"],lead_f=lead["f"],lead_n=lead["n"],
                             lead_maf=lead["maf"],lead_ea=lead["effect_allele"],lead_oa=lead["other_allele"])
        else:
            (pos, _, _), _ = max(((key,val) for key,val in exp.items() if low<=key[0]<=high), key=lambda x:abs(x[1][0]/x[1][1]))
            lead_info = dict(pos=pos,lead_snp="",ref="",alt="",lead_beta="",lead_se="",lead_f="",lead_n="",
                             lead_maf="",lead_ea="",lead_oa="")
        center = lead_info["pos"]
        counts = {}
        for model, cutoff in (("broad",0.1),("strict",0.001)):
            picked = first_n(ranked_vars, cutoff, ref)
            if (platform,model) in expected and not has_saturated_p:
                assert len(picked) == expected[(platform,model)]
            counts[model] = len(picked)
            if gene=="HP":
                assert center==int(frozen["pos_hg38"]) and frozen["lead_snp"]=="rs217184"
                picked = [r for r in picked if int(r["pos"])!=center]
            if not picked:
                for endpoint in outcomes:
                    instrument_rows.append(dict(platform=platform,assay=assay,model=model,outcome=endpoint,index=0,
                                                snp="",pos="",ea="",oa="",bx="",sx="",by="",sy="",
                                                status="no_instrument_after_selection",maf=""))
                continue
            mark = [snp_id(r, ref) for r in picked]
            assert len(mark) == len(set(mark))
            np.savetxt(ROOT/f"{gene}_{platform}_{model}_R.csv", matrix(picked, ref, cutoff),delimiter=",",fmt="%.15g")
            for i, r in enumerate(picked, 1):
                a = ref[r["key"]]
                freq = valid_freq(r["eaf"])
                if freq is None:
                    freq = a["alt_af"] if r["effect_allele"]==a["alt"] else 1-a["alt_af"]
                for endpoint in outcomes:
                    status, hits = evaluate(r, sites[endpoint][int(r["pos"])],r["effect_allele"],r["other_allele"],freq)
                    by, sy = (hits[0][3]*hits[0][1], hits[0][4]) if hits else ("","")
                    instrument_rows.append(dict(platform=platform,assay=assay,model=model,outcome=endpoint,index=i,
                                                snp=mark[i-1],pos=r["pos"],ea=r["effect_allele"],oa=r["other_allele"],
                                                bx=r["beta"],sx=r["se"],by=by,sy=sy,status=status,maf=r["maf"]))
        lead_rows.append(dict(gene=gene,platform=platform,assay=assay,chr=chrom,**lead_info,
                              n_candidates=len(assay_eligible), n_ld_matched=len(ranked_vars),
                              n_iv_r2_lt_0_1=counts["broad"],n_iv_r2_lt_0_001=counts["strict"]))
        if gene!="HP":
            coloc_rows.extend(regional_pairs(chrom,platform,assay,center,exp,sites))
    write(ROOT/f"{gene.lower()}_instruments.csv",instrument_rows)
    if gene!="HP":
        write(ROOT/f"{gene.lower()}_coloc_input.csv",coloc_rows)
    write(ROOT/f"{gene.lower()}_leads.csv",lead_rows)


if __name__=="__main__":
    (coloc_only if "--coloc-only" in sys.argv else prep)(sys.argv[1])
