import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

OUT = Path("outputs")
WORK = Path("work/c1")
Z95 = 1.959963984540054


def read(name):
    with (OUT / name).open() as stream:
        return list(csv.DictReader(stream))


def fmt(value):
    if value in ("", None):
        return "—"
    return format(float(value), ".4g")


def flag(s):
    return s == "TRUE"


def compare(observed, expected):
    assert math.isclose(float(observed), expected, rel_tol=2e-12, abs_tol=1e-15), (observed, expected)


def manual_bh(pairs, n=117):
    ranked = sorted(pairs, key=lambda x: x[1])
    q = 1.0
    final = {}
    for i in range(len(ranked), 0, -1):
        gene, p = ranked[i - 1]
        q = min(q, n*p/i)
        final[gene] = q
    return final


def check_wald(result, prefix, coordinate):
    if coordinate["harmonization"] != "retained":
        assert all(not result[f"{prefix}_{k}"] for k in ("beta", "se", "p", "ci_low", "ci_high"))
        return
    signed_beta = float(coordinate["beta_outcome_aligned"])
    se_y = float(coordinate["se_outcome"])
    b_x = float(coordinate["exposure_beta"])
    beta = signed_beta/b_x
    se = se_y/abs(b_x)
    for k, v in (("beta", beta), ("se", se), ("p", math.erfc(abs(beta/se)/math.sqrt(2))),
                 ("ci_low", beta - Z95*se), ("ci_high", beta + Z95*se)):
        compare(result[f"{prefix}_{k}"], v)


main = read("mr_main_results.csv")
fg = {r["gene"]: r for r in read("mr_hf_nonUKB.csv")}
stage2 = read("c1_stage2_entry.csv")
harm = {(r["gene"], r["outcome"]): r for r in read("c1_stage1_harmonization.csv")}
lead = read("c1_stage1_leads.csv")
assert len(main) == len(fg) == len(lead) == 117 and len(harm) == 351
assert [r["gene"] for r in main] == [r["gene"] for r in lead]
assert hashlib.sha256((OUT / "c1_stage1_leads.csv").read_bytes()).hexdigest() == "cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030"

outcomes = ("lv_mass", "hermes", "finngen")
for row in lead:
    gene = row["gene"]
    assert fg[gene]["lead_snp"] == row["lead_snp"]
    assert all(harm[gene, ep]["lead_snp"] == row["lead_snp"] for ep in outcomes)
for ep in outcomes[:2]:
    qs = manual_bh([(r["gene"], float(r[f"{ep}_p"])) for r in main if r[f"{ep}_p"]])
    for r in main:
        check_wald(r, ep, harm[r["gene"], ep])
        if r["gene"] in qs:
            compare(r[f"{ep}_fdr"], qs[r["gene"]])
            assert flag(r[f"{ep}_fdr_lt_0_05"]) == (qs[r["gene"]] < 0.05)
        else:
            assert not r[f"{ep}_fdr"] and not flag(r[f"{ep}_fdr_lt_0_05"])

for r in main:
    g = r["gene"]
    f = fg[g]
    check_wald(f, "finngen", harm[g, "finngen"])
    if r["hermes_beta"] and f["finngen_beta"]:
        sign = float(r["hermes_beta"]) * float(f["finngen_beta"]) > 0
        inside = float(r["hermes_ci_low"]) <= float(f["finngen_beta"]) <= float(r["hermes_ci_high"])
        assert flag(f["same_sign"]) == sign and flag(f["finngen_in_hermes_95_ci"]) == inside
        assert f["consistency"] == ("consistent" if sign and inside else "discordant")
    else:
        assert f["consistency"] == "not_evaluable"
    assert r["hf_finngen_consistency"] == f["consistency"]

admission = {r["gene"] for r in main if r["stage2_anchor"] == "yes" or
             flag(r["lv_mass_fdr_lt_0_05"]) or flag(r["hermes_fdr_lt_0_05"])}
assert admission == {r["gene"] for r in stage2}

labels = dict(lv_mass="LV mass", hermes="HERMES2 HF", finngen="FinnGen R12 HF")
reasons = {
    "outcome_position_missing": "结局缺少固定 SNP 坐标",
    "allele_mismatch": "结局等位基因不匹配",
    "palindrome_frequency_ambiguous": "回文位点频率无法可靠定向",
    "palindrome_frequency_missing": "回文位点缺少定向所需频率",
    "palindrome_frequency_conflict": "回文位点频率与等位基因方向不符",
    "multiple_matching_outcome_rows": "多个结局记录均匹配",
    "outcome_effect_or_se_invalid": "结局效应或 SE 缺失",
    "liftover_unmapped": "跨版本坐标未映射",
    "liftover_multi_mapping": "跨版本坐标多重映射",
}
hit = {ep: [r for r in main if flag(r[f"{ep}_fdr_lt_0_05"])] for ep in outcomes[:2]}
total = {ep: Counter(v["harmonization"] for (_, e), v in harm.items() if e == ep) for ep in outcomes}
cons = Counter(x["consistency"] for x in fg.values())
hf_cons = Counter(fg[r["gene"]]["consistency"] for r in hit["hermes"])
out = [
    "# C1 阶段 1 Wald 筛选与 C4 HF 核对",
    "",
    "2026-12-03。使用冻结主池 117 个蛋白的首选 cis-pQTL。两个主要结局各自按 117 个假设做 BH 校正，"
    "不可估计项保留在家族分母中。补充池固定为 5 个。",
    "",
    "| 结局 | 可估计 | 不可估计 | BH 家族 | FDR < 0.05 |",
    "|---|---:|---:|---:|---:|",
]
for ep in outcomes:
    n = total[ep]["retained"]
    out.append(f"| {labels[ep]} | {n} | {117-n} | {'117' if ep in hit else '—'} | {str(len(hit[ep])) if ep in hit else '—'} |")

out += [
    "",
    "## 通过主要结局 FDR 的蛋白",
    "",
]
if any(hit.values()):
    out += ["| 主要结局 | 蛋白 | Wald β（95% CI） | P | BH FDR | FinnGen HF 一致性 |",
            "|---|---|---:|---:|---:|---|"]
    consistency_zh = {"consistent": "一致", "discordant": "未达一致性判据", "not_evaluable": "不可判定"}
    for ep, rows in hit.items():
        for r in sorted(rows, key=lambda row: float(row[f"{ep}_fdr"])):
            b, lo, hi, p, q = (fmt(r[f"{ep}_{k}"]) for k in ("beta", "ci_low", "ci_high", "p", "fdr"))
            label = consistency_zh[fg[r["gene"]]["consistency"]] if ep == "hermes" else "—"
            out.append(f"| {labels[ep]} | {r['gene']} | {b}（{lo} 至 {hi}） | {p} | {q} | {label} |")
else:
    out.append("两个主要结局均无蛋白达到 FDR < 0.05。")

out += [
    "",
    "## 阶段 2 入选",
    "",
    f"共 {len(stage2)} 个基因，为主要结局通过 FDR 的蛋白与 6 个锚定基因的并集。"
    f"名单为 {'、'.join(r['gene'] for r in stage2)}。"
    " 完整入选依据见 [阶段 2 名单](c1_stage2_entry.csv)。",
    "",
    "## FinnGen HF 与缺失记录",
    "",
    f"全主池有 {cons['consistent']+cons['discordant']} 个蛋白可同时比较两套 HF 估计。"
    f"{cons['consistent']} 个同时满足同号及 FinnGen 点估计落在 HERMES2 95% CI，"
    f"{cons['discordant']} 个未达一致性判据，{cons['not_evaluable']} 个不可判定。"
    f"HERMES2 FDR 通过蛋白中，一致 {hf_cons['consistent']} 个、未达判据 {hf_cons['discordant']} 个、"
    f"不可判定 {hf_cons['not_evaluable']} 个。FinnGen P 值作为数值报告。",
    "",
]
if hit["hermes"]:
    out += ["| HERMES2 通过蛋白 | FinnGen HF β | FinnGen P | 同号 | 点估计落在 HERMES2 95% CI |",
            "|---|---:|---:|---|---|"]
    for r in sorted(hit["hermes"], key=lambda x: float(x["hermes_fdr"])):
        f = fg[r["gene"]]
        sign = "是" if flag(f["same_sign"]) else "否" if f["same_sign"] else "—"
        inside = "是" if flag(f["finngen_in_hermes_95_ci"]) else "否" if f["finngen_in_hermes_95_ci"] else "—"
        out.append(f"| {r['gene']} | {fmt(f['finngen_beta'])} | {fmt(f['finngen_p'])} | {sign} | {inside} |")
    out.append("")
out += [
    "两套 HF 定义采用 HERMES2 全因 HF 与 FinnGen R12 严格 HF。HERMES2 包含 FinnGen R3，"
    "两 HF 结局可能共享部分芬兰样本。按原样本重叠表解释 deCODE/UKB-PPP 与各结局的配对。"
    " [样本重叠登记](sample_overlap.md) · [HERMES2](https://doi.org/10.1038/s41588-024-02064-3)"
    " · [FinnGen R12 文件字段](https://finngen.gitbook.io/documentation/r12/data-description)",
    "",
]
for ep in outcomes:
    reason_labels = "，".join(f"{reasons.get(k, k)} {v}" for k, v in total[ep].items() if k != "retained")
    if reason_labels:
        out.append(f"- {labels[ep]} 的不可估计原因包括{reason_labels}。")
out += [
    "",
    "每个 Wald 比值用协调后的结局 β 除以暴露 β，采用一阶标准误。LV mass 为结局 GWAS 的转换尺度，"
    "HF 为 log-odds 尺度。HERMES2 使用已核验 MD5 的欧洲 Pheno1 文件，按唯一 GRCh37 坐标查询。"
    "LV mass 与 FinnGen 通过官方发布索引逐位点取数。LV mass 可估计的 109 条记录均报 N=56,210，"
    "登记 N 为 56,204，Wald 比值计算直接使用逐变异 β 和 SE。"
    " [LV mass 登记](https://www.ebi.ac.uk/gwas/studies/GCST90797578)"
    " · [HERMES2 原始研究](https://doi.org/10.1038/s41588-024-02064-3)"
    " · [FinnGen R12 发布清单](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv)",
    "",
    "[主筛选结果](mr_main_results.csv) · [HF 敏感性结果](mr_hf_nonUKB.csv)"
    " · [逐位点协调审计](c1_stage1_harmonization.csv)",
]
(OUT / "c1_stage1_summary.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(json.dumps(dict(estimates={e: dict(total[e]) for e in outcomes},
                      hits={e: [r["gene"] for r in v] for e, v in hit.items()},
                      finngen_consistency=dict(cons), hf_hits_finngen=dict(hf_cons),
                      stage2=[r["gene"] for r in stage2]), ensure_ascii=False))
