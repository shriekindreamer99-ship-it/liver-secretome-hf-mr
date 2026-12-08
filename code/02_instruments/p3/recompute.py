import csv
import gzip
import hashlib
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import requests

from collect_p3_inputs import MAPPING, OUTPUT, P8, STAGE_A, STAGE_A_MAIN, TARGET, WORK, read_csv

ISO_DATE = "2026-12-02"
LD_THRESHOLDS = (0.1, 0.001)
PLATFORM_URLS = {
    "deCODE": "https://download.decode.is/form/folder/proteomics",
    "UKB_PPP": "https://www.synapse.org/Synapse:syn51365303",
}
ANCHORS = {"HP", "TF", "SELENOP", "CP", "HAMP", "FGF21"}
FORM_PENDING = {"deCODE": "requires_official_archive_transfer", "UKB_PPP": "requires_synapse_download"}
SYNAPSE_METADATA_MATCH = {
    "APOH:P02749:OID21072:v1": ("syn51471179", "9081525526b23f722c465bfb80299f3b"),
    "PON1:P27169:OID30704:v1": ("syn52362504", "d903c0e0a2163acbaa81a94697fe8943"),
}


def write_csv(name, rows):
    assert rows
    path = OUTPUT / name
    temp = WORK / (name + ".tmp")
    with temp.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def first_n(candidates, threshold, reference):
    def r_squared(x, y):
        left, right = reference[x["key"]], reference[y["key"]]
        if left["z"] is not None and right["z"] is not None:
            return float(np.dot(left["z"], right["z"])) ** 2
        a, b = left["dose"], right["dose"]
        observed = np.isfinite(a) & np.isfinite(b)
        a, b = a[observed], b[observed]
        if len(a) < 3 or not np.ptp(a) or not np.ptp(b):
            return math.inf
        return float(np.corrcoef(a, b)[0, 1]) ** 2

    retained = []
    for r in candidates:
        if all(r_squared(r, x) < threshold for x in retained):
            retained.append(r)
    assert all(r_squared(x, y) < threshold for x, y in itertools.combinations(retained, 2))
    return retained


def input_ld(variants, extra_roots=()):
    keys = {(r["chr"], int(r["pos"]), *sorted((r["effect_allele"], r["other_allele"]))) for r in variants}
    reference = {}
    samples = None
    for chrom in sorted({k[0] for k in keys}):
        name = f"chr{chrom}.eur.vcf"
        for directory in [Path("work/ld"), WORK / "ld", WORK / "p8_ld", *extra_roots]:
            path = directory / name
            if not path.exists():
                continue
            with path.open() as stream:
                header = next(stream).rstrip().split("\t")
                observed = header[9:]
                if samples is None:
                    samples = observed
                    assert len(samples) == 503
                assert set(samples) == set(observed)
                indices = [header.index(s) for s in samples]
                for line in stream:
                    left = line.rstrip().split("\t")
                    coord = (left[0].removeprefix("chr"), int(left[1]), *sorted(left[3:5]))
                    if coord not in keys:
                        continue
                    gt = [left[i] for i in indices]
                    dose = np.array([np.nan if "." in g else int(g)*2 if len(g) == 1 else g.count("1") for g in gt])
                    valid = np.isfinite(dose)
                    if not valid.any():
                        continue
                    average = dose[valid].mean()
                    effect = dose[valid] - average
                    norm = np.linalg.norm(effect)
                    if not norm:
                        continue
                    record = dict(z=effect/norm if valid.all() else None, dose=dose,
                                  rsid=left[2] if left[2].startswith("rs") else "",
                                  ref=left[3], alt=left[4], alt_af=average/2)
                    if coord in reference:
                        assert np.array_equal(record["dose"], reference[coord]["dose"], equal_nan=True), coord
                    reference[coord] = record
    return reference


def ranked(rows, reference):
    kept = []
    for r in rows:
        key = (r["chr"], int(r["pos"]), *sorted((r["effect_allele"], r["other_allele"])))
        if key in reference:
            kept.append(dict(r, key=key))
    return sorted(kept, key=lambda r: (-float(r["mlp"]), int(r["pos"]), r["key"]))


def snp_id(row, reference):
    ref = reference[row["key"]]
    return row["rsid"] or ref["rsid"] or f"{row['chr']}:{row['pos']}:{ref['ref']}:{ref['alt']}"


def lead_fields(rows, reference):
    if not rows:
        return {}
    top = rows[0]
    ref = reference[top["key"]]
    rsid = top["rsid"] or ref["rsid"]
    mlp = float(top["mlp"])
    return dict(lead_snp=snp_id(top, reference),
                lead_rsid=rsid, lead_p=10**-mlp if mlp < 320 else "", lead_neg_log10_p=top["mlp"],
                lead_beta=top["beta"], lead_se=top["se"], lead_f=top["f"], lead_f_method="beta_se",
                lead_source_row=top["native_id"], lead_chr=top["chr"], lead_pos_hg38=top["pos"],
                lead_ref_hg38=ref["ref"], lead_alt_hg38=ref["alt"], lead_eur_alt_af=ref["alt_af"],
                lead_effect_allele=top["effect_allele"], lead_other_allele=top["other_allele"],
                lead_n=top["n"], lead_maf=top["maf"], lead_eaf=top["eaf"],
                lead_p_tie_count=sum(float(r["mlp"]) == mlp for r in rows))


def vep_query(r):
    return (f'{r["lead_chr"]} {r["lead_pos_hg38"]} . {r["lead_ref_hg38"]} '
            f'{r["lead_alt_hg38"]} . . .')


def annotate(vep, row):
    q = vep_query(row)
    result = vep.get(q)
    if not result:
        return ("unresolved", "", "", "")
    assert result["assembly_name"] == "GRCh38"
    assert result["allele_string"] == row["lead_ref_hg38"] + "/" + row["lead_alt_hg38"]
    terms = sorted({t for tx in result.get("transcript_consequences", [])
                    if tx.get("gene_id") == row["ensembl_id"] and tx.get("variant_allele") == row["lead_alt_hg38"]
                    for t in tx["consequence_terms"]})
    missense = "missense_variant" in terms
    return ("yes" if missense else "no", "†" if missense else "", "|".join(terms),
            result.get("most_severe_consequence", ""))


if __name__ == "__main__":
    base_coverage = {(r["platform"], r["assay"]): r for r in json.loads((WORK / "extract_audit.json").read_text())}
    p8_path = WORK / "p8_extract_audit.json"
    p8_coverage = {(r["platform"], r["assay"]): r for r in json.loads(p8_path.read_text())} if p8_path.exists() else {}
    receipt_path = OUTPUT / "p8_archive_verification.csv"
    receipts = {(r["platform"], r["assay"]): r for r in read_csv(receipt_path)
                if r["verification_status"] == "verified"} if receipt_path.exists() else {}
    p8_coverage = {k: r for k, r in p8_coverage.items() if k in receipts}
    coverage = base_coverage | p8_coverage
    exposure_rows = read_csv(WORK / "eligible.csv")
    p8_eligible = WORK / "p8_eligible.csv"
    if p8_eligible.exists():
        exposure_rows += [r for r in read_csv(p8_eligible) if (r["platform"], r["assay"]) in p8_coverage]
    stage_a_candidates = read_csv(OUTPUT / "iv_variant_audit.csv")
    hp = [r for r in stage_a_candidates
          if r["gene"] == "HP" and r["platform"] == "deCODE" and r["assay"] == "3054_3"]
    reference = input_ld(exposure_rows + hp)
    grouped = defaultdict(list)
    for row in exposure_rows:
        grouped[(row["platform"], row["assay"])].append(row)
    ld_complete = set(base_coverage)
    if not (WORK / "ld_fetch_complete").exists():
        def key(r):
            return r["platform"], r["assay"], r["chr"], r["pos"], tuple(sorted((r["effect_allele"], r["other_allele"])))
        looked_up = {key(r) for r in stage_a_candidates if r["ld_status"] != "reference_pending"}
        ld_complete = {k for k in base_coverage if all(key(r) in looked_up for r in grouped[k])}
    p8_certificate = WORK / "p8_ld_certificate.json"
    current = hashlib.sha256(p8_eligible.read_bytes() if p8_eligible.exists() else b"").hexdigest()
    if p8_certificate.exists() and json.loads(p8_certificate.read_text())["eligible_sha256"] == current:
        ld_complete |= set(p8_coverage)
    else:
        ld_complete |= {k for k in p8_coverage if not grouped[k]}
    manifest = []
    by_gene_platform = defaultdict(list)
    for (platform, assay), gene in sorted(MAPPING.items(), key=lambda x: (x[1], *x[0])):
        stat = coverage.get((platform, assay), {})
        by_gene_platform[(gene, platform)].append(assay)
        m = stat.get("missing", {})
        synapse, md5 = SYNAPSE_METADATA_MATCH.get(assay, ("", "")) if stat else ("", "")
        receipt = receipts.get((platform, assay), {})
        if receipt:
            synapse, md5 = receipt["official_synapse_id"], receipt["verified_md5"]
        underflow, invalid_logp = "", ""
        if stat:
            with gzip.open(stat["raw_path"], "rt") as stream:
                lps = [r["neg_log10_p"] for r in csv.DictReader(stream, delimiter="\t")]
            underflow = sum(lp.lower() in {"inf", "infinity"} for lp in lps)
            invalid_logp = sum(not lp or lp in {"NA", ".", "NaN", "nan"} or float(lp) < 0 for lp in lps)
        manifest.append(dict(
            gene=gene, platform=platform, assay=assay, scope="P8_pending" if gene in P8 else "stage_A_main",
            full_cis_status="local_synapse_md5_match" if synapse else "local_decode_md5_match" if receipt else
                            "local_release_format_verified" if stat else FORM_PENDING[platform],
            source_release_url=f"https://www.synapse.org/Synapse:{synapse}" if synapse else PLATFORM_URLS[platform],
            official_synapse_id=synapse, official_md5_match=md5, checksum_object=receipt.get("checksum_object", ""),
            local_source=stat.get("source", ""),
            source_sha256=stat.get("sha256", ""), source_size=stat.get("size", ""),
            archive_member=stat.get("source_archive_member", ""), cis_chr=stat.get("chr", ""),
            cis_start=stat.get("low", ""), cis_end=stat.get("high", ""),
            flanking_left=stat.get("leading", ""), flanking_right=stat.get("trailing", ""),
            cis_rows=stat.get("cis_rows", ""), eligible_candidates=stat.get("candidates", ""),
            missing_invalid_beta=m.get("beta", ""), missing_invalid_se=m.get("se", ""),
            missing_invalid_maf=m.get("maf", ""), missing_invalid_n=m.get("n", ""),
            missing_invalid_logp=invalid_logp, positive_infinite_logp=underflow, frequency_field=stat.get("frequency_field", ""),
            audit_date=ISO_DATE))
    write_csv("p3_assay_manifest.csv", manifest)

    vep = json.loads(Path("work/vep_results.json").read_text())
    pav = {(r["assay"], r["chr"].removeprefix("chr"), r["pos"], tuple(sorted((r["effect_allele"], r["other_allele"])))):
           r for r in read_csv(WORK / "decode_pav.csv")}
    assay_ranked = {k: ranked(grouped[k], reference) for k in ld_complete}
    new_queries = set()
    for r in assay_ranked.values():
        if r:
            q = vep_query(lead_fields(r, reference))
            if q not in vep:
                new_queries.add(q)
    if new_queries:
        try:
            response = requests.post("https://rest.ensembl.org/vep/human/region", json={"variants": sorted(new_queries)},
                                     headers={"Accept": "application/json"}, timeout=(12, 35))
            response.raise_for_status()
            vep.update({r["input"]: r for r in response.json()})
        except (requests.RequestException, ValueError) as e:
            print("VEP annotation remains unresolved:", type(e).__name__, flush=True)
    availability, missense_audit = [], []
    for old in STAGE_A:
        gene, platform = old["gene"], old["platform"]
        all_assays = by_gene_platform[(gene, platform)]
        checked_assays = [a for a in all_assays if (platform, a) in coverage]
        regional_inputs_complete = bool(all_assays) and len(all_assays) == len(checked_assays)
        is_complete = regional_inputs_complete and all((platform, a) in ld_complete for a in checked_assays)
        scope = "P8_pending" if gene in P8 else "stage_A_main" if gene in STAGE_A_MAIN else "outside_P3"
        status = ("complete" if is_complete else "full_cis_ld_pending" if regional_inputs_complete else "partial" if checked_assays else
                  "outside_P3" if gene not in TARGET else FORM_PENDING[platform] if all_assays else "not_measured")
        counts = ["", ""]
        keep_ids = ["", ""]
        valid = []
        lead = {}
        selected = ""
        if is_complete:
            selected = sorted(checked_assays, key=lambda a: (
                -float(assay_ranked[(platform, a)][0]["mlp"]) if assay_ranked[(platform, a)] else math.inf, a))[0]
            valid = assay_ranked[(platform, selected)]
            lead = lead_fields(valid, reference)
            retained = [first_n(valid, threshold, reference) for threshold in LD_THRESHOLDS]
            counts = [len(k) for k in retained]
            keep_ids = ["|".join(snp_id(r, reference) for r in k) for k in retained]
        annotation_row = dict(old, **lead)
        missense, mark, terms, severe = annotate(vep, annotation_row) if annotation_row["lead_snp"] else ("", "", "", "")
        annotation_assay = selected if is_complete else old["selected_assay"]
        pav_row = pav.get((annotation_assay, annotation_row["lead_chr"], annotation_row["lead_pos_hg38"],
                           tuple(sorted((annotation_row["lead_ref_hg38"], annotation_row["lead_alt_hg38"])))), {})
        same_gene_pav = pav_row.get("pav_same", "")
        risk = ("单平台、需谨慎。HP1/HP2 区域结构变异与 assay 结合风险" if gene == "HP" and platform == "deCODE"
                else "可能的表位效应" if missense == "yes"
                else "原研究同靶基因 PAV 标记，核对结合效应" if same_gene_pav == "Y" else "")
        availability.append(dict(
            gene=gene, ensembl_id=old["ensembl_id"], platform=platform, scope=scope, full_cis_status=status,
            full_assays="|".join(checked_assays), expected_assays="|".join(all_assays),
            selected_full_assay=selected, n_cis_candidates_full=len(grouped[(platform, selected)]) if selected else "",
            n_cis_reference_matched_full=len(valid) if is_complete else "",
            n_iv_r2_lt_0_1=counts[0], n_iv_r2_lt_0_001=counts[1], iv_r2_lt_0_1=keep_ids[0], iv_r2_lt_0_001=keep_ids[1],
            lead_snp_full=lead.get("lead_snp", ""), lead_neg_log10_p_full=lead.get("lead_neg_log10_p", ""),
            lead_beta_full=lead.get("lead_beta", ""), lead_se_full=lead.get("lead_se", ""), lead_maf_full=lead.get("lead_maf", ""),
            lead_eaf_full=lead.get("lead_eaf", ""), lead_n_full=lead.get("lead_n", ""), lead_f_full=lead.get("lead_f", ""),
            lead_p_tie_count_full=lead.get("lead_p_tie_count", ""), lead_missense_full=missense if is_complete else "",
            epitope_flag_full=mark if is_complete else "", assay_risk=risk,
            stage_a_assessment=old["assessment"], stage_a_n_r2_lt_0_1=old["n_iv_r2_lt_0_1"],
            stage_a_n_r2_lt_0_001=old["n_iv_r2_lt_0_001"], stage_a_lead=old["lead_snp"],
            stage_a_lead_missense=old["strongest_snp_missense_in_target_gene"],
            p8_assignment="pending" if gene in P8 else "outside_P8"))
        if annotation_row["lead_snp"] and (not is_complete or valid):
            missense_audit.append(dict(
                gene=gene, platform=platform, assay=annotation_assay,
                anchor="yes" if gene in ANCHORS else "no", scope="full_cis" if is_complete else "stage_A_lead_provisional",
                lead_snp=annotation_row["lead_snp"], chr=annotation_row["lead_chr"], pos_hg38=annotation_row["lead_pos_hg38"],
                ref=annotation_row["lead_ref_hg38"], alt=annotation_row["lead_alt_hg38"],
                target_gene_missense=missense, mark=mark, vep_target_gene_terms=terms,
                vep_locus_most_severe=severe, decode_st02_same_gene_pav=same_gene_pav,
                decode_st02_other_gene_pav=pav_row.get("pav_other", ""),
                decode_st02_row=pav_row.get("st02_row", ""), risk=risk))
    p8 = {r["gene"]: r for r in read_csv(OUTPUT / "iv_eqtl_fallback.csv") if r["gene"] in P8}
    pool_table = []
    for gene, evidence in p8.items():
        rows = [r for r in availability if r["gene"] == gene]
        tested_positive = any(r["n_iv_r2_lt_0_1"] and r["lead_snp_full"] for r in rows)
        coverage_complete = all(r["full_cis_status"] in {"complete", "not_measured"} for r in rows)
        if tested_positive:
            assignment = "main"
        elif not coverage_complete:
            assignment = "pending"
        else:
            state = evidence["eqtl_status"]
            assignment = ("supplement" if state == "eqtl_usable" else
                          "excluded" if state in {"no_usable_eQTL", "no_tested_gene_in_release"} else "pending")
        for r in rows:
            r["p8_assignment"] = assignment
        evidence["p8_assignment"] = assignment
        audited = {"gene": gene, "ensembl_id": evidence["ensembl_id"]}
        for row in rows:
            prefix = "decode" if row["platform"] == "deCODE" else "ukb_ppp"
            evidence[f"{prefix}_r2_lt_0_1"] = row["n_iv_r2_lt_0_1"]
            evidence[f"{prefix}_r2_lt_0_001"] = row["n_iv_r2_lt_0_001"]
            evidence[f"{prefix}_lead"] = row["lead_snp_full"]
            audited.update({
                f"{prefix}_assay": row["expected_assays"],
                f"{prefix}_cis_status": row["full_cis_status"],
                f"{prefix}_eligible_before_reference": row["n_cis_candidates_full"],
                f"{prefix}_eur_reference_matched": row["n_cis_reference_matched_full"],
                f"{prefix}_r2_lt_0_1": row["n_iv_r2_lt_0_1"],
                f"{prefix}_r2_lt_0_001": row["n_iv_r2_lt_0_001"],
                f"{prefix}_lead": row["lead_snp_full"],
            })
        audited.update(gtex_liver_eqtl_status=evidence["eqtl_status"],
                       gtex_liver_eqtl_lead=evidence["lead_snp"], p8_assignment=assignment)
        pool_table.append(audited)
    if p8_coverage:
        write_csv("p8_pool_assignment.csv", sorted(pool_table, key=lambda r: r["gene"]))
    write_csv("iv_availability_v2.csv", availability)
    write_csv("p7_lead_variant_audit.csv", missense_audit)

    hp_candidates = ranked(hp, reference)
    hp_fixed_exclusion = [[r for r in first_n(hp_candidates, t, reference) if r["rsid"] != "rs217184"]
                          for t in LD_THRESHOLDS]
    details = dict(
        p8=sorted(p8.values(), key=lambda r: r["gene"]),
        hp_exclusion=[[snp_id(r, reference) for r in rows] for rows in hp_fixed_exclusion],
        full=[r for r in availability if r["full_cis_status"] == "complete"],
        missense_total=sum(r["target_gene_missense"] == "yes" for r in missense_audit),
        vep_total=len(missense_audit),
        p7_anchors=[r for r in missense_audit if r["anchor"] == "yes"])
    (WORK / "analysis_summary.json").write_text(json.dumps(details, ensure_ascii=False, indent=2) + "\n")
    import report
