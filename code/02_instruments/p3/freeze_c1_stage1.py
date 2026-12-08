import csv
import hashlib
import math
from pathlib import Path

from collect_p3_inputs import OUTPUT, STAGE_A, WORK, read_csv


anchors = {r["gene"] for r in read_csv(OUTPUT / "list_anchor.csv")}
stage_a = [r for r in STAGE_A if r["assessment"] == "confirmed"
           and r["platform"] == r["preferred_platform_for_gene"]]
p8 = {r["gene"] for r in read_csv(OUTPUT / "p8_pool_assignment.csv") if r["p8_assignment"] == "main"}
supplements = [r for r in read_csv(OUTPUT / "iv_eqtl_fallback.csv") if r["pool_assessment"] == "eqtl_only_confirmed"]
p8_variants = read_csv(WORK / "p8_eligible.csv")
p8_assignment = read_csv(OUTPUT / "iv_availability_v2.csv")
marks = read_csv(OUTPUT / "p7_lead_variant_audit.csv")


def instrument(gene, ensembl, origin, platform, assay, snp, chrom, pos, ref, alt, ea, oa,
               beta, se, mlp, f, f_method, source, missense, risk, exposure_eaf="", reference_eaf=""):
    assert math.isfinite(float(beta)) and float(beta) != 0
    assert float(f) > 10 and float(mlp) > -math.log10(5e-8)
    assert set((ea, oa)) == set((ref, alt)) and ref != alt and set((ref, alt)) <= set("ACGT")
    assert int(pos) > 0 and assay
    return dict(gene=gene, ensembl_id=ensembl, origin=origin, platform=platform, assay=assay,
                lead_snp=snp, chr_hg38=chrom, pos_hg38=pos, ref_hg38=ref, alt_hg38=alt,
                effect_allele=ea, other_allele=oa, exposure_beta=beta, exposure_se_reported=se,
                exposure_effect_allele_frequency=exposure_eaf, reference_eur_effect_allele_frequency=reference_eaf,
                exposure_neg_log10_p=mlp, exposure_first_stage_f=f, exposure_f_method=f_method,
                exposure_source=source, lead_same_gene_missense=missense, assay_risk=risk,
                stage2_anchor="yes" if gene in anchors else "no")


leads = []
for r in stage_a:
    v2 = next(x for x in p8_assignment if x["gene"] == r["gene"] and x["platform"] == r["platform"])
    af = float(r["lead_eur_alt_af"])
    ref_eaf = af if r["lead_effect_allele"] == r["lead_alt_hg38"] else 1 - af
    leads.append(instrument(
        r["gene"], r["ensembl_id"], "stage_A", r["platform"], r["selected_assay"], r["lead_snp"],
        r["lead_chr"], r["lead_pos_hg38"], r["lead_ref_hg38"], r["lead_alt_hg38"], r["lead_effect_allele"],
        r["lead_other_allele"], r["lead_beta"], r["lead_se"], r["lead_neg_log10_p"], r["lead_f"],
        r["lead_f_method"], r["lead_source_row"], r["strongest_snp_missense_in_target_gene"],
        v2["assay_risk"], reference_eaf=f"{ref_eaf:.10g}"))

for gene in sorted(p8):
    supported = [r for r in p8_assignment if r["gene"] == gene and r["full_cis_status"] == "complete"
                 and r["lead_snp_full"] and int(r["n_iv_r2_lt_0_1"]) > 0]
    assert len(supported) == 1, (gene, len(supported))
    r = supported[0]
    [site] = [m for m in marks if m["gene"] == gene and m["platform"] == r["platform"]
              and m["assay"] == r["selected_full_assay"] and m["lead_snp"] == r["lead_snp_full"]]
    [native] = [x for x in p8_variants if x["gene"] == gene and x["platform"] == r["platform"]
                and x["assay"] == r["selected_full_assay"] and x["chr"] == site["chr"]
                and x["pos"] == site["pos_hg38"] and
                {x["effect_allele"], x["other_allele"]} == {site["ref"], site["alt"]}]
    assert native["beta"] == r["lead_beta_full"] and native["se"] == r["lead_se_full"]
    leads.append(instrument(
        gene, r["ensembl_id"], "P8", r["platform"], r["selected_full_assay"], r["lead_snp_full"],
        site["chr"], site["pos_hg38"], site["ref"], site["alt"], native["effect_allele"], native["other_allele"],
        native["beta"], native["se"], native["mlp"], native["f"], "beta_se",
        "P8 full cis / " + native["native_id"], site["target_gene_missense"], r["assay_risk"],
        exposure_eaf=native["eaf"]))

main = {r["gene"] for r in leads}
assert len(stage_a) == 112 and len(p8) == 5 and len(leads) == len(main) == 117
assert len({r["ensembl_id"] for r in leads}) == 117
assert len(supplements) == 5 and not main.intersection(r["gene"] for r in supplements)
assert sorted(anchors & main) == ["CP", "FGF21", "HAMP", "HP", "SELENOP", "TF"]
archive = OUTPUT / "c1_stage1_leads.csv"
temp = WORK / "c1_stage1_leads.csv.tmp"
with temp.open("w", newline="") as f:
    writer = csv.DictWriter(f, list(leads[0]))
    writer.writeheader()
    writer.writerows(sorted(leads, key=lambda r: r["gene"]))
if archive.exists() and archive.read_bytes() != temp.read_bytes():
    raise SystemExit("The existing frozen manifest differs from the generated list.")
temp.replace(archive)
print("Frozen stages", len(stage_a), len(p8), "main", len(main), "supplement", len(supplements))
print("Anchors", sorted(anchors & main))
print("SHA-256", hashlib.sha256(archive.read_bytes()).hexdigest())
