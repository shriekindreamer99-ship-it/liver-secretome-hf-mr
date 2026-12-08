import hashlib
from pathlib import Path

from prepare_cis_mr import read, write

OUT = Path("outputs")
BATCHES = {
    "1": ["SELENOP","ITIH3","ITIH1","APOH","AGT"],
    "2": ["LEAP2","NPW"],
    "3": ["LPA","MST1","C2","APOA2"],
    "anchor_MDE": ["HAMP","TF","CP","HP","FGF21"],
}


def yes_no(outcomes, condition):
    subset = [r for r in outcomes if condition(r) and r["passes"] in {"TRUE","FALSE"}]
    if not subset:
        return "—"
    return "✓" if any(r["passes"]=="TRUE" for r in subset) else "✗"


def update_audits(path):
    if not path.exists():
        return
    tissue = read(path)
    for row in tissue:
        result = OUT/f"c2_{row['gene'].lower()}_liver_coloc.csv"
        regional = read(result) if result.exists() else []
        row["liver_regional_coloc"] = (";".join(f"{r['platform']}={r['pp_h4'] or 'unavailable'}" for r in regional)
                                      if regional else "pending_regional_pqtl")
    write(path,tissue)


def evidence_row(gene, batch, enrollment):
    ivw = OUT/f"c2_{gene.lower()}_ivw.csv"
    outcome_path = OUT/f"c2_{gene.lower()}_coloc.csv"
    liver_path = OUT/f"c2_{gene.lower()}_liver_coloc.csv"
    outcomes = read(outcome_path) if outcome_path.exists() else []
    liver = read(liver_path) if liver_path.exists() else []
    multi = read(ivw) if ivw.exists() else []
    cross_platform = {"lv_mass":"—","hermes":"—"}
    finn_consistency = []
    if multi:
        iv = {(r["platform"],r["model"],r["outcome"]):r for r in multi}
        platforms = sorted({r["platform"] for r in multi})
        if len(platforms)==2:
            for endpoint in cross_platform:
                hits = [iv[p,"broad",endpoint] for p in platforms]
                if all(r["beta"] and r["p"] for r in hits):
                    cross_platform[endpoint] = ("✓（可能部分样本重叠）" if float(hits[0]["beta"])*float(hits[1]["beta"])>0
                                               and all(float(r["p"])<.05 for r in hits) else "✗")
        for p in platforms:
            if gene=="HP":
                continue
            h, f = iv[p,"broad","hermes"], iv[p,"broad","finngen"]
            passing = consistency(h,f)
            finn_consistency.append(f"{p}:{'✓' if passing=='consistent' else '✗' if passing=='discordant' else '—'}")
    status = ("MDE 及去最强 SNP 敏感性完成" if gene=="HP" and multi else
              "MDE 已完成" if batch=="anchor_MDE" else
              "阶段 2 已完成" if multi and outcomes and liver else "待补分析")
    liver_status = yes_no(liver,lambda r:True)
    if liver_status=="✓" and not any(r["passes"]==r["candidate_point_directions_agree"]=="TRUE" for r in liver):
        liver_status = "✗（共定位通过，方向未达一致）"
    return dict(gene=gene,batch=batch,stage1_LV_mass_FDR=enrollment["lv_mass_fdr"],
                stage1_HERMES2_FDR=enrollment["hermes_fdr"],
                stage1_LV_mass_FDR_pass="✓" if enrollment["lv_mass_fdr_lt_0_05"]=="TRUE" else "✗",
                stage1_HERMES2_FDR_pass=("✓" if enrollment["hermes_fdr_lt_0_05"]=="TRUE" else
                                        "✗" if enrollment["hermes_fdr"] else "—"),
                stage2_LV_mass_coloc=yes_no(outcomes,lambda r:r["outcome"]=="lv_mass"),
                stage2_HERMES2_coloc=yes_no(outcomes,lambda r:r["outcome"]=="hermes"),
                stage2_liver_source_coloc=liver_status,
                stage2_LV_mass_cross_platform=cross_platform["lv_mass"],
                stage2_HERMES2_cross_platform=cross_platform["hermes"],stage2_FinnGen_HF_consistency=" / ".join(finn_consistency),
                stage1_FinnGen_HF_consistency=enrollment["hf_finngen_consistency"],status=status)


def consistency(h,f):
    if not h["beta"] or not f["beta"]:
        return "not_evaluable"
    beta = float(f["beta"])
    return ("consistent" if beta*float(h["beta"])>0 and float(h["ci_low"])<=beta<=float(h["ci_high"])
            else "discordant")


def index_results(genes):
    for file, title in [("ivw","c2_multisnp_results.csv"),("coloc","c2_outcome_coloc.csv"),
                        ("liver_coloc","c2_liver_coloc.csv"),("robust","c2_robust_results.csv")]:
        rows = []
        for gene in genes:
            if gene=="HP":
                continue
            path = OUT/f"c2_{gene.lower()}_{file}.csv"
            if path.is_file():
                rows.extend(read(path))
        if rows:
            if file in {"coloc","liver_coloc"}:
                for r in rows:
                    n = int(r["n_snps"])
                    for key, default in (("p1_effective",1e-4),("p2_effective",1e-4),("p12_effective",1e-5)):
                        r[key] = (1/(n+1) if default*n>=1 else default) if r["passes"] in {"TRUE","FALSE"} else ""
                    r["posterior_pattern"] = ("not_evaluable" if not r["pp_h4"] or r["pp_h4"]=="NA" else
                                              "shared_signal" if r["passes"]=="TRUE" else
                                              "probable_distinct_signals" if float(r["pp_h3"])>.8 else
                                              "below_shared_threshold")
            write(OUT/title,rows)


if __name__=="__main__":
    assert hashlib.sha256((OUT/"c1_stage2_entry.csv").read_bytes()).hexdigest()=="88455aea544039a3fd3c0cba979678f9e39fdc5479db457dd02bbd56b31b8b91"
    assert hashlib.sha256((OUT/"c1_stage1_leads.csv").read_bytes()).hexdigest()=="cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030"
    original = {r["gene"]: r for r in read(OUT/"c1_stage2_entry.csv")}
    rows = [evidence_row(gene,batch,original[gene]) for batch,genes in BATCHES.items() for gene in genes]
    assert len(rows)==16 and {x["gene"] for x in rows}==set(original)
    write(OUT/"evidence_ladder.csv",rows)
    update_audits(OUT/"c2_batch1_liver_eqtl.csv")
    update_audits(OUT/"c2_liver_eqtl_audit.csv")
    order = [r["gene"] for r in rows]
    index_results(order)
    iv = read(OUT/"c2_multisnp_results.csv")
    models = {(r["gene"],r["platform"],r["model"],r["outcome"]):r for r in iv}
    out = []
    for h in iv:
        if h["outcome"]!="hermes":
            continue
        gene, platform, model = (h[k] for k in ("gene","platform","model"))
        f = models[(gene,platform,model,"finngen")]
        out.append(dict(gene=gene,platform=platform,assay=h["assay"],model=model,
                        stage1_HERMES2_FDR=original[gene]["hermes_fdr"],HERMES2_k=h["k"],HERMES2_beta=h["beta"],
                        HERMES2_ci_low=h["ci_low"],HERMES2_ci_high=h["ci_high"],HERMES2_p=h["p"],
                        FinnGen_k=f["k"],FinnGen_beta=f["beta"],FinnGen_ci_low=f["ci_low"],FinnGen_ci_high=f["ci_high"],
                        FinnGen_p=f["p"],consistency=consistency(h,f)))
    write(OUT/"c2_finngen_consistency.csv",out)
