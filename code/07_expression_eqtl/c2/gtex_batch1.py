import csv
import gzip
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests


OUT = Path("outputs")
BASE = "https://gtexportal.org/api/v2/association/dyneqtl"
GENES = ["SELENOP", "ITIH3", "ITIH1", "APOH", "AGT"]


def associations(gencode, variant, tissue):
    r = requests.get(BASE, params=dict(datasetId="gtex_v8", gencodeId=gencode,
                                      tissueSiteDetailId=tissue, variantId=variant), timeout=25)
    if r.status_code == 400:
        detail = r.json().get("detail", "")
        if "does not have sufficient expression" in detail and gencode in detail and tissue in detail:
            return dict(beta=None, se=None, p=None, n=None, status="insufficient_expression")
        if any(x in detail.lower() for x in ("variant not found","could not find variant","variant does not exist","insufficient genotype")):
            return dict(beta=None, se=None, p=None, n=None, status="variant_unavailable")
    r.raise_for_status()
    x = r.json()
    assert (x["gencodeId"], x["tissueSiteDetailId"], x["variantId"]) == (gencode, tissue, variant)
    summary = dict(beta=float(x["nes"]), se=float(x["error"]), p=float(x["pValue"]),
                   maf=float(x["maf"]), n=sum(int(x[k]) for k in ("hetCount","homoAltCount","homoRefCount")),
                   status="available")
    assert all(math.isfinite(summary[k]) for k in ("beta","se","p","maf"))
    assert summary["se"] > 0 and 0 <= summary["p"] <= 1 and 0 <= summary["maf"] <= 0.5
    return summary


def liver_eqtl_row(gene):
    lead, e = leads[gene], liver[gene]
    variant = f"chr{lead['chr_hg38']}_{lead['pos_hg38']}_{lead['ref_hg38']}_{lead['alt_hg38']}_b38"
    x = associations(e["gene_id"], variant, "Liver")
    z = associations(e["gene_id"], variant, "Heart_Left_Ventricle")
    factor = 1 if lead["effect_allele"]==lead["alt_hg38"] else -1
    bp = float(lead["exposure_beta"])
    q = float(e["qval"])
    liver_beta = x["beta"]*factor if x["beta"] is not None else None
    row = dict(gene=gene, ensembl_id=e["gene_id"], pqtl_assay=lead["assay"], pqtl_lead_rsid=lead["lead_snp"],
               pqtl_lead_grch38=variant, aligned_effect_allele=lead["effect_allele"], pqtl_beta=bp,
               liver_same_snp_n=x["n"], liver_same_snp_beta_aligned=liver_beta,
               liver_same_snp_se=x["se"], liver_same_snp_p=x["p"],
               liver_same_snp_point_direction_matches_pqtl=bp*liver_beta > 0 if liver_beta is not None else None,
               liver_best_rsid=e["rs_id_dbSNP151_GRCh38p7"], liver_best_variant_grch38=e["variant_id"],
               liver_best_beta_per_alt=e["slope"], liver_best_se=e["slope_se"], liver_best_p=e["pval_nominal"],
               liver_gene_q=q, liver_egene_q_lt_0_05=q < .05, liver_regional_coloc="pending_full_regional_eqtl")
    f = dict(gene=gene, ensembl_id=e["gene_id"], snp=lead["lead_snp"], variant_grch38=variant,
             effect_allele=lead["effect_allele"], liver_beta=liver_beta, liver_se=x["se"],
             liver_p=x["p"], liver_n=x["n"], lv_beta=z["beta"]*factor if z["beta"] is not None else None,
             lv_se=z["se"], lv_p=z["p"], lv_n=z["n"],
             same_point_direction=x["beta"]*z["beta"]>0 if None not in (x["beta"],z["beta"]) else None,
             dataset="GTEx_v8_dynamic_eqtl",
             status="exploratory_same_snp" if x["status"]==z["status"]=="available" else f"Liver_{x['status']}|LV_{z['status']}")
    return row, f


def write(name, rows):
    with (OUT/name).open("w", newline="") as f:
        csv_out = csv.DictWriter(f, fieldnames=list(rows[0]))
        csv_out.writeheader()
        csv_out.writerows(rows)


if __name__ == "__main__":
    requested = sys.argv[1:] or GENES
    source_qc = "c2_liver_eqtl_audit.csv" if sys.argv[1:] else "c2_batch1_liver_eqtl.csv"
    with gzip.open("work/liver.egenes.gz","rt") as f:
        liver = {r["gene_name"]: r for r in csv.DictReader(f,delimiter="\t") if r["gene_name"] in set(requested)|{"APOH"}}
    with (OUT/"c1_stage1_leads.csv").open() as f:
        leads = {r["gene"]: r for r in csv.DictReader(f) if r["gene"] in requested}
    control = liver["APOH"]
    x = associations(control["gene_id"],control["variant_id"],"Liver")
    assert math.isclose(x["beta"],float(control["slope"]),rel_tol=5e-5)
    assert math.isclose(x["p"],float(control["pval_nominal"]),rel_tol=.01)
    with ThreadPoolExecutor(max_workers=6) as p:
        tissue, directions = zip(*p.map(liver_eqtl_row,requested))
    for name, recent, fallback in ((source_qc,tissue,"c2_batch1_liver_eqtl.csv"),
                                  ("eqtl_liver_vs_LV.csv",directions,"eqtl_liver_vs_LV.csv")):
        load = OUT/name if (OUT/name).exists() else OUT/fallback
        with load.open() as f:
            original = {r["gene"]:r for r in csv.DictReader(f)}
        original.update({r["gene"]:r for r in recent})
        write(name,list(original.values()))
