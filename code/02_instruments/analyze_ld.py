import csv
import itertools
import json
import math
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import ndtri_exp

work, out = Path("work"), Path("outputs")
ld = work / "ld"
pqtls = ("deCODE", "UKB_PPP")
gtex = "GTEx_v8_Liver"
platforms = (*pqtls, gtex)

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def write(path, rows):
    rows = list(rows)
    with path.open("w",newline="") as f:
        writer = csv.DictWriter(f,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

lock = read(out/"list_locked.csv")
gene_data = {r["gene"]:r for r in lock}
candidates = read(work/"candidates.csv")
assays = read(work/"assays.csv")
gtex_cover = {r["gene"]:r for r in read(work/"eqtl_coverage.csv")}
full = {r["assay"] for r in read(work/"full_decode_coverage.csv")}
by_assay = defaultdict(list)
by_platform = defaultdict(list)
expected = {r["chr"] for r in candidates}
reference = {}
files = {f.name.removeprefix("chr").removesuffix(".eur.vcf"): f for f in ld.glob("chr*.eur.vcf")}
assert not set(files)-expected, set(files)-expected
samples = sorted({r["sample"] for r in csv.DictReader((work/"onekg_panel").open(),delimiter="\t") if r["super_pop"]=="EUR"})

for c, f in files.items():
    with f.open() as stream:
        header = next(stream).rstrip().split("\t")
        assert len(header) == 512 and sorted(header[9:]) == samples
        columns = [header.index(s) for s in samples]
        for line in stream:
            row = line.rstrip().split("\t")
            if not row:
                continue
            rid, ref, alt = row[2:5]
            pos = int(row[1])
            assert row[0] == "chr"+c
            key = f"{c}:{pos}:{min(ref,alt)}:{max(ref,alt)}"
            def gt_dose(value):
                if "." in value:
                    return np.nan
                assert all(x in "01|/" for x in value), value
                return value.count("1") if len(value)>1 else int(value)*2
            dosage = np.array([gt_dose(row[i]) for i in columns])
            z = dosage[np.isfinite(dosage)]
            assert key not in reference or np.array_equal(dosage,reference[key][-1],equal_nan=True), key
            reference[key] = (rid,ref,alt,bool(len(z)>1 and (z.min()!=z.max())),len(z),dosage)

for r in candidates:
    r["pos"] = int(r["pos"])
    r["mlp"] = float(r["mlp"])
    r["p"] = 10**-r["mlp"] if r["mlp"] < 320 else ""
    key = f'{r["chr"]}:{r["pos"]}:' + ":".join(sorted((r["effect_allele"],r["other_allele"])))
    r["key"] = key
    r["f"] = (ndtri_exp(-math.log(2) - r["mlp"]*math.log(10))**2
              if r["f_method"] == "normal_equivalent_from_marginal_p" else float(r["f"]))
    assert r["f"] > 10 and r["mlp"] > -math.log10(5e-8)
    v = reference.get(key)
    r["ld_status"] = ("reference_pending" if r["chr"] not in files else
                       "absent_or_allele_mismatch" if not v else "eur_monomorphic" if not v[3] else "matched")
    r["ref_hg38"] = v[1] if v else ""
    r["alt_hg38"] = v[2] if v else ""
    r["eur_n_genotyped"] = v[4] if v else ""
    r["eur_alt_af"] = float(np.nanmean(v[5])/2) if v and v[4]>0 else ""
    r["snp"] = r["rsid"] or (v[0] if v and v[0].startswith("rs") else key)
    r["keep_r2_lt_0_1"] = False
    r["keep_r2_lt_0_001"] = False
    r["max_r2_if_kept_main"] = ""
    r["max_r2_if_kept_strict"] = ""
    by_assay[(r["gene"],r["platform"],r["assay"])].append(r)

@lru_cache(maxsize=None)
def r2(key1,key2):
    x,y = reference[key1][-1],reference[key2][-1]
    valid = np.isfinite(x)&np.isfinite(y)
    xv,yv=x[valid],y[valid]
    if len(xv)<3 or np.ptp(xv)==0 or np.ptp(yv)==0:
        return math.inf
    return float(np.corrcoef(xv,yv)[0,1]**2)

assay_meta = {(r["gene"],r["platform"],r["assay"]):r for r in assays if r["included"]=="True"}
valid_by_group = defaultdict(list)
for key, rows in by_assay.items():
    ranked = sorted((r for r in rows if r["ld_status"] == "matched"),
                    key=lambda r:(-r["mlp"],r["pos"],r["key"]))
    for field, threshold, ld_field in [("keep_r2_lt_0_1",0.1,"max_r2_if_kept_main"),
                                       ("keep_r2_lt_0_001",0.001,"max_r2_if_kept_strict")]:
        keep = []
        for r in ranked:
            max_r2 = max((r2(*sorted((r["key"],x["key"]))) for x in keep), default=0)
            if max_r2 < threshold:
                r[field] = True
                r[ld_field] = max_r2
                keep.append(r)
        assert all(r2(*sorted((x["key"],y["key"]))) < threshold for x,y in itertools.combinations(keep,2))
    valid_by_group[key] = ranked

def platform_rows():
    for gene in gene_data:
        for platform in pqtls:
            all_assays = [k for k in assay_meta if k[:2]==(gene,platform)]
            all_assays.sort(key=lambda k:(-valid_by_group[k][0]["mlp"] if valid_by_group[k] else math.inf,k[2]))
            first = all_assays[0] if all_assays else None
            checked = valid_by_group[first]
            eligible = sum(len(v) for k,v in by_assay.items() if k[:2]==(gene,platform))
            complete = bool(all_assays) and platform=="deCODE" and all(k[2] in full for k in all_assays)
            status = ("confirmed" if checked else "not_on_platform" if not first else
                      "no_iv_in_full_input" if complete and all(r["ld_status"] != "reference_pending"
                      for a in all_assays for r in by_assay[a]) else "pQTL_unresolved")
            lead = checked[0] if checked else {}
            if lead:
                assert lead["keep_r2_lt_0_1"] and lead["keep_r2_lt_0_001"]
            row = dict(gene=gene,ensembl_id=gene_data[gene]["ensembl_id"],platform=platform,
                       assessment=status,assays="|".join(a[2] for a in all_assays),
                       selected_assay=first[2] if checked else "",
                       selected_assay_coverage="full_cis" if checked and first[2] in full else "published_signals" if checked else "",
                       n_nominal_candidates_platform=eligible,
                       n_eur_matched_selected_assay=len(checked) if checked else 0 if status!="pQTL_unresolved" else "",
                       n_iv_r2_lt_0_1=sum(r["keep_r2_lt_0_1"] for r in checked) if checked else 0 if status!="pQTL_unresolved" else "",
                       n_iv_r2_lt_0_001=sum(r["keep_r2_lt_0_001"] for r in checked) if checked else 0 if status!="pQTL_unresolved" else "",
                       lead_snp=lead.get("snp",""),lead_rsid=lead.get("rsid",""),lead_p=lead.get("p",""),
                       lead_neg_log10_p=lead.get("mlp",""),lead_beta=lead.get("beta",""),lead_se=lead.get("se",""),lead_f=lead.get("f",""),
                       lead_f_method=lead.get("f_method",""),lead_source_row=lead.get("source_row",""),
                       lead_chr=lead.get("chr",""),lead_pos_hg38=lead.get("pos",""),lead_ref_hg38=lead.get("ref_hg38",""),
                       lead_alt_hg38=lead.get("alt_hg38",""),lead_eur_alt_af=lead.get("eur_alt_af",""),
                       lead_effect_allele=lead.get("effect_allele",""),lead_other_allele=lead.get("other_allele",""))
            yield row

p_rows = list(platform_rows())
vep_path = work/"vep_results.json"
vep = json.loads(vep_path.read_text()) if vep_path.exists() else {}
pqtl_gene_status = {}
for gene in gene_data:
    rows = [r for r in p_rows if r["gene"]==gene]
    pqtl_gene_status[gene] = ("confirmed" if any(r["assessment"]=="confirmed" for r in rows) else
                             "pQTL_unresolved" if any(r["assessment"]=="pQTL_unresolved" for r in rows) else "no_usable_pQTL")
    retained = next((r["platform"] for r in rows if r["assessment"]=="confirmed"),"")
    for r in rows:
        r["preferred_platform_for_gene"] = retained
        r["strongest_snp_missense_in_target_gene"] = ""
        r["possible_epitope_effect"] = ""
        r["vep_target_gene_terms"] = ""
        if not r["lead_snp"]:
            continue
        query = f'{r["lead_chr"]} {r["lead_pos_hg38"]} . {r["lead_ref_hg38"]} {r["lead_alt_hg38"]} . . .'
        result = vep.get(query)
        if result is None:
            r["strongest_snp_missense_in_target_gene"] = "unresolved"
            continue
        assert result["allele_string"] == r["lead_ref_hg38"]+"/"+r["lead_alt_hg38"]
        terms = sorted({t for x in result.get("transcript_consequences",[])
                        if x.get("gene_id")==r["ensembl_id"] and x.get("variant_allele")==r["lead_alt_hg38"]
                        for t in x["consequence_terms"]})
        r["vep_target_gene_terms"] = "|".join(terms)
        missense = "missense_variant" in terms
        r["strongest_snp_missense_in_target_gene"] = "yes" if missense else "no"
        r["possible_epitope_effect"] = "flag" if missense else ""

e_rows = []
for gene in gene_data:
    pstatus = pqtl_gene_status[gene]
    if pstatus == "confirmed":
        continue
    candidates_e = [r for (g,p,a),xs in by_assay.items() if g==gene and p==gtex for r in xs]
    valid = sorted((r for r in candidates_e if r["ld_status"]=="matched"),key=lambda r:(-r["mlp"],r["pos"]))
    coverage = gtex_cover[gene]
    best = float(coverage["best_p"]) if coverage["best_p"] else 1.0
    threshold = float(coverage["nominal_dump_threshold"]) if coverage["nominal_dump_threshold"] not in {"","NA"} else 0
    q = float(coverage["qval"]) if coverage["qval"] not in {"","NA"} else 1
    complete = best>=5e-8 or (threshold>=5e-8 and q<=0.05)
    if valid:
        status = "eqtl_usable"
    elif not coverage["best_p"]:
        status = "no_tested_gene_in_release"
    elif complete and all(r["ld_status"]!="reference_pending" for r in candidates_e):
        status = "no_usable_eQTL"
    else:
        status = "eQTL_unresolved"
    lead = valid[0] if valid else {}
    e_rows.append(dict(gene=gene,ensembl_id=gene_data[gene]["ensembl_id"],tissue="Liver",
                       exposure_type="组织层暴露",pqtl_status=pstatus,eqtl_status=status,
                       pool_assessment=("eqtl_only_confirmed" if pstatus=="no_usable_pQTL" and status=="eqtl_usable" else
                                        "neither_usable_confirmed" if pstatus=="no_usable_pQTL" and status in {"no_tested_gene_in_release","no_usable_eQTL"} else "unresolved"),
                       gtex_best_nominal_p=coverage["best_p"],gtex_gene_qval=coverage["qval"],
                       gtex_association_coverage="complete_for_threshold" if complete else "catalogued_pairs_only",
                       n_eligible_candidates=len(candidates_e),
                       n_iv_r2_lt_0_1=sum(r["keep_r2_lt_0_1"] for r in valid) if valid else "" if status=="eQTL_unresolved" else 0,
                       n_iv_r2_lt_0_001=sum(r["keep_r2_lt_0_001"] for r in valid) if valid else "" if status=="eQTL_unresolved" else 0,
                       lead_snp=lead.get("snp",""),lead_variant_hg38=lead.get("original_variant",""),
                       lead_beta=lead.get("beta",""),lead_se=lead.get("se",""),lead_p=lead.get("p",""),lead_f=lead.get("f",""),
                       lead_source=lead.get("source_row","")))

p_counts = Counter(pqtl_gene_status.values())
e_counts = Counter(r["pool_assessment"] for r in e_rows)
counts = dict(locked=len(lock),pqtls_confirmed=p_counts["confirmed"],pqtls_unresolved=p_counts["pQTL_unresolved"],
              no_pqtl_confirmed=p_counts["no_usable_pQTL"],eqtl_only_confirmed=e_counts["eqtl_only_confirmed"],
              no_iv_confirmed=e_counts["neither_usable_confirmed"],pool_unresolved=e_counts["unresolved"],
              eqtl_positive_pqtl_pending=sum(r["eqtl_status"]=="eqtl_usable" and r["pqtl_status"]=="pQTL_unresolved" for r in e_rows),
              eqtl_unresolved_for_any_no_pqtl=sum(r["eqtl_status"]=="eQTL_unresolved" for r in e_rows),
              ld_status=dict(Counter(r["ld_status"] for r in candidates)),reference_missing=sorted(expected-set(files)),
              platform_status={p:dict(Counter(r["assessment"] for r in p_rows if r["platform"]==p)) for p in pqtls},
              both_platforms=sum(sum(r["assessment"]=="confirmed" for r in p_rows if r["gene"]==g)==2 for g in gene_data),
              vep_status=dict(Counter(r["strongest_snp_missense_in_target_gene"] for r in p_rows if r["lead_snp"])))
assert len(lock)==counts["pqtls_confirmed"]+counts["eqtl_only_confirmed"]+counts["no_iv_confirmed"]+counts["pool_unresolved"]
assert len(p_rows)==2*len(lock)
write(out/"iv_availability.csv",p_rows)
write(out/"iv_eqtl_fallback.csv",e_rows)
write(out/"iv_variant_audit.csv",sorted(candidates,key=lambda r:(r["gene"],r["platform"],r["assay"],-r["mlp"],r["pos"])))
(work/"counts.json").write_text(json.dumps(counts,indent=2)+"\n")
print(json.dumps(counts,indent=2))
