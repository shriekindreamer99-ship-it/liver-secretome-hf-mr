import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

work, out = Path("work"), Path("outputs")
counts = json.loads((work/"counts.json").read_text())

def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))

objective = rows(out/"list_objective.csv")
anchors = rows(out/"list_anchor.csv")
locked = rows(out/"list_locked.csv")
pqtl = rows(out/"iv_availability.csv")
eqtl = rows(out/"iv_eqtl_fallback.csv")
variants = rows(out/"iv_variant_audit.csv")
assert not counts["reference_missing"], counts["reference_missing"]
assert counts["vep_status"].get("unresolved",0)==0
assert {a["gene"] for a in anchors} == {"HAMP","SELENOP","TF","CP","HP","HPX","FGF21"}
assert {r["gene"] for r in locked} == {r["gene"] for r in objective + anchors}
assert len(locked) == len({r["ensembl_id"] for r in locked}) == len({r["gene"] for r in locked})
assert len(pqtl) == 2*len(locked)

digest = hashlib.sha256((out/"list_locked.csv").read_bytes()).hexdigest()
assert digest == (work/"locked.sha256").read_text().strip()
n = counts["locked"]
has = counts["pqtls_confirmed"]
unknown = counts["pqtls_unresolved"]
supp = counts["eqtl_only_confirmed"]
none = counts["no_iv_confirmed"]
unclassified = counts["pool_unresolved"]
both = counts["both_platforms"]
assert has+supp+none+unclassified == n
assert has>=10
for row in pqtl:
    if row["assessment"]!="confirmed":
        continue
    assert float(row["lead_f"])>10 and float(row["lead_neg_log10_p"])>7.3010299956
    for col in ("n_iv_r2_lt_0_1","n_iv_r2_lt_0_001"):
        assert int(row[col])>=1
    assert row["strongest_snp_missense_in_target_gene"] in {"yes","no"}
    assert row["lead_snp"]
pstatus = counts["platform_status"]
anchor_order = ["HAMP","SELENOP","TF","CP","HP","HPX","FGF21"]
lead_keys = {}
for row in pqtl:
    if row["assessment"]=="confirmed":
        k=(row["gene"],row["platform"],row["selected_assay"],row["lead_pos_hg38"])
        lead_keys[k]=row
variants_by_key = {
    (r["gene"],r["platform"],r["assay"],r["pos"]):r for r in variants
    if (r["gene"],r["platform"],r["assay"],r["pos"]) in lead_keys
    and r["keep_r2_lt_0_1"]=="True"
}
def cell(r):
    if r["assessment"]=="not_on_platform":
        return "未测"
    if r["assessment"]!="confirmed":
        return "待定"
    v = variants_by_key[(r["gene"],r["platform"],r["selected_assay"],r["lead_pos_hg38"])]
    assert v["snp"] == r["lead_snp"]
    label = r["lead_snp"]
    count = f'{r["n_iv_r2_lt_0_1"]}/{r["n_iv_r2_lt_0_001"]}'
    p = f'P={float(r["lead_p"]):.2g}' if r["lead_p"] else f'-log₁₀P={float(r["lead_neg_log10_p"]):.2f}'
    mark = "，错义†" if r["strongest_snp_missense_in_target_gene"]=="yes" else ""
    return f'{label}（{count}，{p}，F={float(r["lead_f"]):.1f}{mark}）'
anchor_table = "\n".join("| "+g+" | "+" | ".join(cell(r) for r in pqtl if r["gene"]==g)+" |" for g in anchor_order)
eq_pending = sorted(r["gene"] for r in eqtl if r["eqtl_status"]=="eqtl_usable" and r["pqtl_status"]=="pQTL_unresolved")
eq_supp = sorted(r["gene"] for r in eqtl if r["pool_assessment"]=="eqtl_only_confirmed")
eq_none = sorted(r["gene"] for r in eqtl if r["pool_assessment"]=="neither_usable_confirmed")
pool_pending = sorted(r["gene"] for r in eqtl if r["pool_assessment"]=="unresolved")
hp = next(r for r in pqtl if r["gene"]=="HAMP" and r["platform"]=="deCODE")
mx = f"{hp['lead_snp']}，P={float(hp['lead_p']):.2g}，近似 F={float(hp['lead_f']):.1f}"
hp_eq = float(next(r["best_p"] for r in rows(work/"eqtl_coverage.csv") if r["gene"]=="HAMP"))

def list_txt(values):
    return "、".join(values) if values else "无"

lines=f"""# 阶段 A Go / No-Go 判定

**Go（≥10 档）。{n} 个锁定蛋白中，已确认至少 {has} 个有可用的 cis-pQTL。** 主检验池范围为 {has}–{has+unknown}，上下界均落在 Go 档。2026-12-02 完成分档。阶段 A 只读取暴露资料和 LD 参考基因型。结局表只核对登记元数据。阶段 B 未启动。

## A1–A6 结果

| 项目 | 确认数 | 口径 |
|---|---:|---|
| 锁定名单 | {n} | HPA v26.0 客观名单 {len(objective)} 个，7 个锚定基因全部在其中 |
| 主检验池 | {has} | deCODE 确认 {pstatus["deCODE"]["confirmed"]} 个，UKB-PPP 确认 {pstatus["UKB_PPP"]["confirmed"]} 个，两平台均确认 {both} 个。按编码基因取并集 |
| 仅肝脏 eQTL | {supp} | {list_txt(eq_supp)} |
| 两类工具均无 | {none} | 两个平台均可确认无可用 pQTL，GTEx v8 Liver 也无可用工具 |
| 最终归池待定 | {unclassified} | {unknown} 个 pQTL 未排除。其中肝脏 eQTL 已确认者为{(' '+list_txt(eq_pending)) if eq_pending else '无'} |

归池待定基因为 {list_txt(pool_pending)}。两类工具均无的基因为 {list_txt(eq_none)}。样本和关联覆盖只对应已锁定的平台与版本。

## 锚定基因

每个 SNP 后的两个计数依次对应 r² < 0.1 和 r² < 0.001。deCODE ST02 行的 F 为边际 P 对应的正态等价 Z²。† 表示最强 SNP 在编码基因的转录本中为错义变异，提示可能有表位效应。

| 基因 | deCODE SomaScan | UKB-PPP Olink |
|---|---|---|
{anchor_table}

**HAMP** 在 deCODE ST02 有可用的血浆 cis-pQTL（{mx}），1000 Genomes EUR 参考中匹配到该 SNP，参考 ALT 频率约 0.10%（503 人中 1 个等位基因拷贝）。GTEx v8 Liver 的最小名义 P 为 {hp_eq:.3g}。**HPX** 在 deCODE 有 assay，当前公开表未见符合条件的信号，肝脏 eQTL 也未达锁定阈值。HPX 的蛋白组归池需完整 deCODE cis 统计量才能确认。

## 覆盖和复核

- 除 APOH 和 PON1 的本机原始 deCODE 文件外，deCODE 主要使用 2021 论文 ST01/ST02，UKB-PPP 使用 2023 论文 ST3/ST9。补充表的收录标准比本项目的 P 阈值更严格。逐 assay 的计数与 lead SNP 对应实际可核验的候选范围，完整 cis 文件可能改变这些结果。主检验池确认数足以决定分档。 [deCODE 原始研究](https://doi.org/10.1038/s41588-021-00978-w) · [UKB-PPP 原始研究](https://doi.org/10.1038/s41586-023-06592-6)
- 所有候选所在染色体均使用同一 NYGC 30× release 的 503 名 EUR 样本核对 GRCh38 位置和等位基因。变异表中有 {counts["ld_status"].get("absent_or_allele_mismatch",0)} 条 assay–变异记录无法在该面板匹配，有 {counts["ld_status"].get("eur_monomorphic",0)} 条在 EUR 中无基因型变异。所有入选 SNP 通过 P 与 F 门槛。Ensembl VEP 116 已核完 {sum(counts["vep_status"].values())} 条平台 lead 记录，其中 {counts["vep_status"].get("yes",0)} 条标为目标基因错义。 [1000 Genomes NYGC 30×](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/) · [Ensembl VEP](https://rest.ensembl.org/documentation/info/vep_region_post)
- A5 使用 GTEx v8 Liver 的 eGenes 和显著 variant–gene pairs。若该基因的最小名义 P 已高于阈值，可直接排除。未在该组织获得合格测试的基因按该版本无可用工具处理。GTEx 组织层结果单独登记。 [GTEx v8 方法](https://gtexportal.org/home/methods)
- 名单 SHA-256 为 `{digest}`。锁定名单、逐平台核查和偏离详见 [list_locked.csv](list_locked.csv)、[iv_availability.csv](iv_availability.csv)、[iv_eqtl_fallback.csv](iv_eqtl_fallback.csv)、[iv_variant_audit.csv](iv_variant_audit.csv) 与 [deviation_log.md](deviation_log.md)。
"""
(out/"go_nogo_summary.md").write_text(lines,encoding="utf-8")

meta = f"""# 运行日志

| 日期 | 阶段 | 结果 |
|---|---|---|
| 2026-12-02 | A1 | HPA v26.0 归档下载，客观筛出 {len(objective)} 个 |
| 2026-12-02 | A2 | 7 个锚定基因与客观名单全部重合 |
| 2026-12-02 | A3 | 并集 {n} 个。SHA-256 `{digest}` |
| 2026-12-02 | A4 | deCODE 确认 {pstatus["deCODE"]["confirmed"]} 个，UKB-PPP 确认 {pstatus["UKB_PPP"]["confirmed"]} 个，两平台均确认 {both} 个，去重 {has} 个 |
| 2026-12-02 | A5 | {supp} 个已确认仅有肝脏 eQTL，{len(eq_pending)} 个 eQTL 已确认但 pQTL 尚待核验，{none} 个已确认两者均无 |
| 2026-12-02 | A6 | 主检验池 {has}–{has+unknown}，判定 Go。阶段 B 未启动 |

## 暴露版本与文件

| 来源 | 本次实际输入 |
|---|---|
| HPA | v26.0，`proteinatlas.tsv.zip`，2026-12-02 下载。SHA-256 `{hashlib.sha256((work/"hpa26.tsv.zip").read_bytes()).hexdigest()}`。 [归档下载](https://v26.proteinatlas.org/download/proteinatlas.tsv.zip) |
| deCODE | Ferkingstad 2021，SomaScan v4，GRCh38。补充 ST01/ST02，以及全量文件 `8288_27_APOH_b2_Glycoprotein_I.txt.gz`、`4261_55_PON1_paraoxonase_1.txt.gz` 的 cis 区域。 [原始研究](https://doi.org/10.1038/s41588-021-00978-w) · [官方发布页](https://www.decode.com/summarydata/) |
| UKB-PPP | Sun 2023，Olink Explore 3072，EUR discovery，GRCh38。补充 ST3（assay）、ST9（边际 beta、SE、P）。 [原始研究](https://doi.org/10.1038/s41586-023-06592-6) · [全量访问说明](https://registry.opendata.aws/ukbppp/) |
| GTEx | v8 GRCh38，`GTEx_Analysis_v8_eQTL.tar` 中的 `Liver.v8.egenes.txt.gz` 和 `Liver.v8.signif_variant_gene_pairs.txt.gz`。 [GTEx 下载页](https://gtexportal.org/home/downloads/adult-gtex) |
| LD 与变异注释 | IGSR/NYGC 30× GRCh38，`20220422_3202_phased_SNV_INDEL_SV`，chrX 使用同目录的 v2。以 Phase 3 标签限定 503 名 EUR（CEU、FIN、GBR、IBS、TSI）。VEP 116，按坐标、等位基因和 Ensembl 编码基因注释。 [IGSR VCF 目录](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) · [VEP](https://rest.ensembl.org/documentation/info/vep_region_post) |

## 结局表登记资料

只用了论文方法、数据登记和发布清单的元数据，未读取 GWAS 结局汇总统计。选定的登记版本如下。

| 项目 | 登记版本 | 样本量、族裔和 UKB |
|---|---|---|
| 原始 LV mass | Khurshid 2023，GCST90244711，CMR 未指数化质量 | 43,230，多祖源，以欧洲为主，含 UKB。 [论文](https://www.nature.com/articles/s41467-023-37173-w) · [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90244711) |
| 主要 HF | Henry 2025，HERMES2_GWAS_HF_EUR，all-cause HF | 139,533 病例、1,568,809 对照，共 1,708,342，欧洲，含 UKB。 [论文](https://doi.org/10.1038/s41588-024-02064-3) · [数据门户](https://kp4cd.org/index.php/node/1560) |
| HF 敏感性 | FinnGen R12 I9_HEARTFAIL，Heart failure, strict | 37,653 病例、462,695 对照，共 500,348，芬兰，无 UKB。 [R12 manifest](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv) |
| LVEF | Tadros 2025，GCST90435261，单性状 | 36,083，欧洲或未报告，含 UKB。本地输入对应关系待核。 [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90435261) |
| GLS | Tadros 2025，GCST90435266，单性状 | 35,052，欧洲或未报告，含 UKB。本地 `GLS.tsv` 文件名不足以确认同一版本。 [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90435266) |
| 高血压性心脏病 | FinnGen R12 I9_HYPTENSHD | 11,728 病例、345,634 对照，共 357,362，芬兰，无 UKB。 [R12 manifest](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv) |
| 肝脂肪 | Haas 2021，GCST90029073 | 32,974，欧洲，含 UKB。本机文件名带对应登记号。 [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903759/) · [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90029073) |

## 筛查细节

- HPA 池以 Ensembl ID 锁定。平台按编码基因、UniProt 和基因位置匹配，MST1 的 HPA UniProt 字段为空，使用 NCBI Gene 4485 和 UKB-PPP ST3 的坐标确认 P26927。 [NCBI Gene MST1](https://www.ncbi.nlm.nih.gov/gene/4485)
- cis 蛋白工具取基因起止各加 1 Mb，经双等位 SNP、P < 5e-8、F > 10 及参考匹配后，按边际 P 贪心 LD 筛选。同平台多 assay 分别筛选，平台表展示 lead P 最小的可用 assay。变异审计保留各 assay 的判定。
- LD 为 EUR 基因型剂量之间的 Pearson r²。chrX 非 PAR 区单倍体按 0/2 编码。每对保留 SNP 均复核严格小于当档阈值。没有增加 MAF 阈值。
- 数值范围内可存储的 P 写入 p 字段，极小 P 以负 log₁₀P 记录。deCODE ST02 使用边际 beta 和同模型边际 P。若只有边际 P，则把正态等价 Z² 标为近似 F，并保留 SE 空值。
"""
(out/"run_log.md").write_text(meta,encoding="utf-8")

dev = f"""# 偏离日志

| 日期 | 阶段 | 偏离内容 | 原因 | 对结果的潜在影响 |
|---|---|---|---|---|
| 2026-12-02 | 0 / A | 结局表在 A 的元数据核对中填完。LVEF 和 GLS 使用公开登记号，既有本地文件对应关系待核 | 清单缺少数据编号，GLS 本地文件名不含编号，LVEF 未定位到可确认版本的本地文件名 | A 的名单、工具和判定独立于结局登记。所有 GWAS 结局数据保持未打开 |
| 2026-12-02 | A4 | deCODE 绝大多数 assay 使用 ST02，UKB-PPP 使用 ST9 | deCODE 逐 assay 下载需提供机构与邮件获取链接，UKB-PPP 全量数据的公开注册页标注受控。两个 deCODE assay 已有本机全量文件 | 公开表只覆盖已报告信号。逐 assay SNP 数和最强 SNP 可能改变。仍有 {unknown} 个基因无法排除合格 pQTL。已确认阳性数足以固定 Go 档 |
| 2026-12-02 | A4 | deCODE ST02 有边际 beta 和 P，缺边际 SE 时报告正态等价 F 近似 | 官方补充表未提供逐行边际 SE | 正态等价值用于筛查，可核验 P 阈值。精确 F 待逐 assay 文件中的 beta 和 SE 配对 |
| 2026-12-02 | A4 | 部分报告 SNP 在参考面板缺失、等位基因无法匹配或在 EUR 无变异 | 原研究与 NYGC 的变异覆盖、样本和等位基因表示不同 | 这些 SNP 无法进行锁定的 LD 检验，详情见逐变异审计 |
| 2026-12-02 | A5 | 使用 GTEx eGenes 和显著 variant–gene pairs | GTEx v8 Liver 全关联文件的官方入口为 requester-pays，公开归档有组织最佳名义 P 和按基因阈值导出的显著配对 | 在可核实的覆盖范围内报告。pQTL 仍待定的基因即使有 eQTL，也保持待归池 |
"""
(out/"deviation_log.md").write_text(dev,encoding="utf-8")
print(f"Verified \u2192 Go: {n} total; {has}–{has+unknown} main; {supp} eqtl-only; {none} neither; {unclassified} unresolved")
