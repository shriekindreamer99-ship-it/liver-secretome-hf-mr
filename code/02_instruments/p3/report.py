import json
from collections import Counter

from collect_p3_inputs import OUTPUT, WORK, read_csv

summary = json.loads((WORK / "analysis_summary.json").read_text())
assays = read_csv(OUTPUT / "p3_assay_manifest.csv")
full = summary["full"]
assignments = Counter(r["p8_assignment"] for r in summary["p8"])
local = [r for r in assays if r["full_cis_status"].startswith("local_")]
remaining = Counter(r["platform"] for r in assays if r not in local)
intake = OUTPUT / "p8_archive_verification.csv"
intake_verified = intake.exists() and all(r["verification_status"] == "verified" for r in read_csv(intake))
p8_status = f"P8 仍有 {assignments['pending']} 个待定" if assignments["pending"] else "P8 的 12 个基因已归池"


lines = [
    "# C1 跑前审计（2026-12-02）",
    "",
    f"**状态为资料待补。** P3 已复算本机可用档案，{p8_status}，P7 已核查当前可见 lead。"
    "完整统计版 Go/No-Go 和 FDR 家族待确认。按用户指令，C1 与 C4 保持待启。",
    "",
    "## P3 完整 cis 数据",
    "",
    "| 目标范围 | deCODE 有归档 / 应获取 assay | UKB-PPP 有归档 / 应获取 assay |",
    "|---|---:|---:|",
]
for scope, label in [("stage_A_main", "阶段 A 暂定主池的 112 个蛋白"), ("P8_pending", "P8 待定的 12 个基因")]:
    counts = []
    for platform in ("deCODE", "UKB_PPP"):
        a = [r for r in assays if r["scope"] == scope and r["platform"] == platform]
        counts.append(f"{sum(x['full_cis_status'].startswith('local_') for x in a)} / {len(a)}")
    lines.append(f"| {label} | {counts[0]} | {counts[1]} |")

lines += [
    "",
    f"已从 {len(local)} 个匹配 assay 提取完整区域，并对已完成 LD 位点匹配的 assay 复算工具。"
    "每个区域都在完整来源中找到左右区间外侧位点，"
    "按统一 GRCh38 基因边界上下游各 1 Mb 提取全部变异。beta、SE、MAF、N 均有值。"
    "deCODE 使用发布的 ImpMAF，UKB-PPP 用 A1FREQ 换算 MAF。APOH deCODE 有 6 个发布 P 下溢为 0 的记录，"
    "保留原始 Infinity 和 beta/SE，沿用同 P 按坐标顺序并标注并列。"
    "APOH 和 PON1 的 UKB-PPP 归档通过 Synapse MD5 反查确认。",
    "",
    ("P8 所用 15 份归档由用户下载。11 份 deCODE 按官方校验文件对解压后的文本求 MD5，4 份 UKB-PPP 以原始 TAR 的 MD5 反查 Synapse 对应记录。"
     " [P8 归档校验](p8_archive_verification.csv)" if intake_verified else "归档按发布格式和校验状态分别记录。"),
    "",
    "| 基因 | 平台 | 完整 cis 行数 | 达到 P/F 且为双等位 SNP | EUR 参考匹配 | r² < 0.1 | r² < 0.001 |",
    "|---|---|---:|---:|---:|---:|---:|",
]
for r in full:
    a = next(x for x in assays if x["platform"] == r["platform"] and x["assay"] == r["selected_full_assay"])
    cells = [r["gene"], r["platform"], a["cis_rows"], r["n_cis_candidates_full"],
             r["n_cis_reference_matched_full"], r["n_iv_r2_lt_0_1"], r["n_iv_r2_lt_0_001"]]
    lines.append("| " + " | ".join(map(str, cells)) + " |")

lines += [
    "",
    "EUR 参考与阶段 A 相同，按边际 P 逐 assay 贪心筛选，逐对复核 LD。所有有测量但缺完整统计的行保留空白正式工具数。"
    "主表保留阶段 A 便于追溯的数值。PON1 的 deCODE 完整文件无达到 P 和 F 条件的双等位 SNP。",
    "",
    f"其余主池完整输入仍待补，deCODE {remaining['deCODE']} 个 assay，UKB-PPP {remaining['UKB_PPP']} 个 assay。"
    "deCODE 已通过用户授权目录查全文件，命令行批量传输曾中断。UKB-PPP 按欧洲 discovery 目录补齐。"
    " [deCODE 官方下载页](https://download.decode.is/form/folder/proteomics)"
    " · [UKB-PPP 欧洲 discovery 目录](https://www.synapse.org/Synapse:syn51365303)"
    " · [AWS 受控访问登记](https://registry.opendata.aws/ukbppp/)",
    "",
    "## P8 归池与 Go/No-Go",
    "",
    "| 基因 | deCODE 工具数，两档 LD | UKB-PPP 工具数，两档 LD | GTEx 肝脏 eQTL 核查 | 归池 |",
    "|---|---:|---:|---|---|",
]
for r in summary["p8"]:
    gene = r["gene"]
    a = [x for x in assays if x["gene"] == gene]
    d = [x["assay"] for x in a if x["platform"] == "deCODE"]
    u = [x["assay"] for x in a if x["platform"] == "UKB_PPP"]
    t = ("合格，" + r["lead_snp"] if r["eqtl_status"] == "eqtl_usable" else
         "已测，未达锁定阈值" if r["eqtl_status"] == "no_usable_eQTL" else
         "GTEx v8 Liver 无可用测试" if r["eqtl_status"] == "no_tested_gene_in_release" else "待核")
    state = {"pending": "待完整 pQTL", "main": "主检验池", "supplement": "补充池", "excluded": "排除"}[r["p8_assignment"]]
    def numbers(prefix, measured):
        count = r[f"{prefix}_r2_lt_0_1"]
        return "未测" if not measured else "待核" if count == "" else f"{count} / {r[f'{prefix}_r2_lt_0_001']}"
    lines.append(f"| {gene} | {numbers('decode', d)} | {numbers('ukb_ppp', u)} | {t} | {state} |")
lines += [
    "",
    f"阶段 A 的参照数为主池 112、补充池 5。P8 当前归入主池 {assignments['main']} 个、补充池 {assignments['supplement']} 个、"
    f"排除 {assignments['excluded']} 个、待定 {assignments['pending']} 个。"
    f"按现有证据更新的暂计为主池 {112 + assignments['main']}、补充池 {5 + assignments['supplement']}。"
    "其余区域补齐后按完整统计复点 Go/No-Go，确定最终主池与 FDR 家族。最终主池小于 10 的暂停规则保持有效。",
    "",
    ("IL27 对应的 UKB-PPP assay 名为 EBI3_IL27，测量靶标同时列有两个亚基。IL27 的工具限定在 IL27 的 cis 窗口，结果表保留原 assay 名。"
     if intake_verified else ""),
    "",
    ("[P8 逐基因归池与证据](p8_pool_assignment.csv)" if intake.exists() else ""),
    "",
    "## P7 错义与 assay 风险",
    "",
    f"当前审计覆盖 {summary['vep_total']} 个平台 lead，"
    f"{summary['missense_total']} 个 lead 具有同基因错义注释，标 † 并注明可能的表位效应。"
    "以下锚定蛋白来自阶段 A 领头工具。P3/P8 完成后复核全部正式 lead 及并列信号。",
    "",
    "| 基因 | 平台 | 当前 lead | 同靶基因错义 | deCODE ST02 同靶基因 PAV 标记 |",
    "|---|---|---|---|---|",
]
for r in summary["p7_anchors"]:
    lines.append(f"| {r['gene']} | {r['platform']} | {r['lead_snp']} | {'是†' if r['mark'] else '无'} | "
                 f"{r['decode_st02_same_gene_pav'] or '—'} |")
hp_r2, hp_strict = summary["hp_exclusion"]
lines += [
    "",
    "CP 与 HAMP 的当前 lead 本身未见靶基因错义注释，但原始 ST02 另有同靶基因 PAV 标记。"
    "两类注释分别入表，作为后续 assay 结合风险核对依据。 [deCODE ST02 原始研究](https://www.nature.com/articles/s41588-021-00978-w)",
    "",
    "HP 局部有 HP1/HP2 的外显子拷贝数变异，会影响蛋白结构及聚合。SomaScan 读数可能受到蛋白构型和试剂结合影响。"
    "当前未证实 rs217184 与结构变异的单倍型关系，对其做平台风险标记，统一表述为「单平台、需谨慎」。"
    "对同一 assay 预设 HP 敏感性为从已锁定的工具列表删除最强 SNP、不补入代理。"
    "当前最强 SNP 为 rs217184，待完整 cis 统计复核。"
    " [HP 结构变异原始研究](https://www.nature.com/articles/ng.3510)"
    " · [两平台结合效应比较](https://www.nature.com/articles/s41467-021-27164-0)",
    "",
    f"使用现有 HP deCODE assay 3054_3 补充表工具作暴露侧预演，去掉 rs217184 后，"
    f"r² < 0.1 有 {len(hp_r2)} 个，r² < 0.001 有 {len(hp_strict)} 个。"
    f"预演 SNP 为 {', '.join(hp_r2) or '无'}，严格版为 {', '.join(hp_strict) or '无'}。"
    "各候选的完整 cis 统计与 MR 均待后续阶段。",
    "",
    "关联统计取自 [P3 assay 清单](p3_assay_manifest.csv)，工具级汇总见 [iv_availability_v2.csv](iv_availability_v2.csv)，"
    "逐 lead 的 GRCh38 等位基因和注释见 [P7 lead 审计](p7_lead_variant_audit.csv)。"
    " [Ensembl VEP](https://rest.ensembl.org/documentation/info/vep_region_post)",
]
pending_ld = sum(r["full_cis_status"] == "full_cis_ld_pending"
                 for r in read_csv(OUTPUT / "iv_availability_v2.csv"))
if pending_ld:
    lines.insert(18, f"另有 {pending_ld} 个完整区域的锁定 LD 参考位点仍在获取，正式工具数暂留空白。\n")
target = WORK / "p3_p8_p7_audit.md.tmp"
target.write_text("\n".join(lines) + "\n", encoding="utf-8")
target.replace(OUTPUT / "p3_p8_p7_audit.md")
