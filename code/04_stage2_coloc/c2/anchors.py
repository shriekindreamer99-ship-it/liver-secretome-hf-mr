import csv
import math
from pathlib import Path
from statistics import NormalDist

OUT = Path("outputs")
ANCHORS = ["HAMP", "TF", "CP", "HP", "FGF21"]
DECODE = {"HAMP": (0.001, 0.0014, "ST02:13663"), "TF": (0.008, 0.2701, "ST02:19053"),
          "CP": (0.004, 0.0039, "ST02:19145"), "HP": (0.158, 0.1835, "ST02:10260")}
ALPHA, POWER = 0.05, 0.80
NORMAL = NormalDist()
Z = NORMAL.inv_cdf(1-ALPHA/2)
EAF_FGF21 = 0.456623  # Sun ST9, discovery A1, assay OID21402.
META = {
    "lv_mass": ("GCST90797578", 56210, 0),
    "hermes": ("HERMES2_Pheno1_EUR", 1_708_342, 139_533),
    "finngen": ("FinnGen_R12_I9_HEARTFAIL", 500_348, 37_653),
}


def table(name):
    with (OUT / name).open() as f:
        return {r["gene"]: r for r in csv.DictReader(f)}


def power_at(a):
    return NORMAL.cdf(a-Z) + NORMAL.cdf(-a-Z)


def minimum_standard_errors():
    low, high = 0.0, 8.0
    for _ in range(70):
        middle = (low+high)/2
        if power_at(middle) < POWER:
            low = middle
        else:
            high = middle
    return (low+high)/2


def text_value(x):
    return "—" if x in ("", None) else f"{float(x):.4g}"


def or_text(x):
    return "—" if x in ("", None) else text_value(math.exp(float(x)))


def run():
    main = table("mr_main_results.csv")
    finn = table("mr_hf_nonUKB.csv")
    frozen = table("c1_stage1_leads.csv")
    z_power = minimum_standard_errors()
    assert abs(power_at(z_power)-POWER) < 1e-12
    rows = []
    for gene in ANCHORS:
        original = frozen[gene]
        beta = float(original["exposure_beta"])
        if gene == "FGF21":
            maf = min(EAF_FGF21, 1-EAF_FGF21)
            r2 = 2*maf*(1-maf)*beta**2
            r2_method, reference = "standardized_beta_and_Sun_ST9_discovery_MAF", "ST9:5471"
        else:
            r2, maf, reference = DECODE[gene]
            r2_method = "deCODE_ST02_reported_variant_variance"
        for label, (id_, n, cases) in META.items():
            data = main[gene] if label != "finngen" else finn[gene]
            by, se, lo, hi = [data[f"{label}_{col}"] for col in ("beta", "se", "ci_low", "ci_high")]
            estimated = data[f"{label}_harmonization"] == "retained"
            assert estimated == bool(by and se and lo and hi)
            actual = z_power*float(se) if estimated else ""
            info = cases*(n-cases)/n if cases else n
            plan = z_power/math.sqrt(info*r2)
            rows.append(dict(
                gene=gene, lead_snp=original["lead_snp"], platform=original["platform"], assay=original["assay"],
                outcome=id_, outcome_scale="log_odds" if cases else "transformed_LV_mass", alpha_two_sided=ALPHA,
                target_power=POWER, pQTL_beta=beta, pQTL_study_maf=maf, exposure_r2=r2, r2_method=r2_method,
                exposure_source=reference, outcome_N_for_planning=n, cases_for_planning=cases or "",
                planning_information=info, planning_mde_absolute=plan,
                observed_wald_mde_absolute=actual, observed_wald_mde_OR_increase=math.exp(actual) if cases and estimated else "",
                empirical_beta=by, empirical_se=se, empirical_ci_95_low=lo, empirical_ci_95_high=hi,
                largest_absolute_effect_in_ci=max(abs(float(lo)), abs(float(hi))) if estimated else "",
                status="observed_SE_calibrated" if estimated else "planning_only_" + data[f"{label}_harmonization"],
            ))
    assert len(rows) == 15
    with (OUT / "mde_table.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    s, f, p = main["SELENOP"], finn["SELENOP"], frozen["SELENOP"]
    assert p["lead_snp"] == "rs10038285" and p["effect_allele"] == "A"
    assert p["lead_same_gene_missense"] == "no" and f["consistency"] == "consistent"
    assert all(float(value)>0 for value in [p["exposure_beta"], s["lv_mass_beta"], s["hermes_beta"], f["finngen_beta"]])
    lines = [
        "# SELENOP 补充报告",
        "",
        "领头工具是 rs10038285（GRCh38 5:42689438，G>A）。效应等位基因 A 对 UKB-PPP 测得的 SELENOP 水平是正向，"
        "β=0.103295，SE=0.008513，P=6.95×10⁻³⁴，F=147.2。UKB-PPP 发现集 A 频率为 0.732715。",
        "",
        "等位基因与转录本审计未检出 SELENOP 错义后果。Sun 等补充表 ST9 将该位点标注为 GHR 内含子变异。"
        "锁定的两个平台中，只有 UKB-PPP 的 Olink assay SELENOP:P49908:OID30745:v1 提供了该蛋白的工具。"
        "deCODE 2021 的分析 assay 清单无匹配覆盖。 [UKB-PPP 原文与 ST9](https://www.nature.com/articles/s41586-023-06592-6)"
        " · [错义注释审计](p7_lead_variant_audit.csv)",
        "",
        "| 结局 | Wald β（95% CI） | P | BH FDR | OR（95% CI） |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, key, row in [("LV mass","lv_mass",s), ("HERMES2 HF","hermes",s), ("FinnGen R12 HF","finngen",f)]:
        b, l, h, pval = [row[f"{key}_{col}"] for col in ("beta","ci_low","ci_high","p")]
        effect = f"{text_value(b)}（{text_value(l)} 至 {text_value(h)}）"
        odds = f"{or_text(b)}（{or_text(l)} 至 {or_text(h)}）" if key != "lv_mass" else "—"
        lines.append(f"| {name} | {effect} | {text_value(pval)} | {text_value(row.get(key+'_fdr'))} | {odds} |")
    lines += [
        "",
        "三个点估计均为正向，HERMES2 HF 通过阶段 1 的 BH 阈值，FinnGen 点估计也落在 HERMES2 95% CI 内。"
        "LV mass 的 95% CI 跨 0。",
        "",
        "UKB-PPP 暴露与 HERMES2 HF 共享 UKB 队列来源，按可能部分重叠处理。目前公开资料无法确定个体交集与比例。"
        "FinnGen R12 HF 敏感性结局排除 UKB。HERMES2 纳入 FinnGen R3，因此两套 HF 结局仍可能共享芬兰样本。"
        " [HERMES2 原始研究](https://doi.org/10.1038/s41588-024-02064-3)"
        " · [HERMES 队列名录](https://www.hermesconsortium.org/members/)"
        " · [样本重叠表](sample_overlap.md)",
        "",
        "本报告依据冻结的单工具及阶段 1 结果。完整 cis 文件到位后，按第一批流程做多工具分析和共定位。",
    ]
    (OUT / "selenop_supplement.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("Anchor MDE rows", len(rows), "observed",sum(r["status"]=="observed_SE_calibrated" for r in rows))
    for r in rows:
        if r["gene"] == "HAMP":
            print("HAMP",r["outcome"],r["observed_wald_mde_absolute"],r["planning_mde_absolute"],r["empirical_ci_95_low"],r["empirical_ci_95_high"])


if __name__ == "__main__":
    run()
