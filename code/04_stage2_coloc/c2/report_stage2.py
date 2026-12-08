from collections import Counter
from pathlib import Path
from math import isfinite

from prepare_cis_mr import read

OUT = Path("outputs")
LABEL = {"lv_mass":"LV mass","hermes":"HERMES2 HF","finngen":"FinnGen HF"}
PLATFORM = {"deCODE":"deCODE","UKB_PPP":"UKB-PPP"}
BATCHES = [["SELENOP","ITIH3","ITIH1","APOH","AGT"],["LEAP2","NPW"],["LPA","MST1","C2","APOA2"]]
GENES = [gene for group in BATCHES for gene in group]


def num(value,digits=3):
    return f"{float(value):.{digits}g}" if value not in ("",None) and isfinite(float(value)) else "—"


def interval(r,stem=""):
    return f'{num(r[stem+"beta"])}（{num(r[stem+"ci_low"])} 至 {num(r[stem+"ci_high"])}）'


def combined():
    inventory = read(OUT/"c2_cis_iv_availability.csv")
    assays = {(r["gene"],r["platform"]):r for r in inventory}
    ivw = read(OUT/"c2_multisnp_results.csv")
    coloc = read(OUT/"c2_outcome_coloc.csv")
    liver = read(OUT/"c2_liver_coloc.csv")
    hp = read(OUT/"c2_hp_ivw.csv")
    anchors = read(OUT/"mde_table.csv")
    finn = read(OUT/"c2_finngen_consistency.csv")
    assert len(assays)==19 and {r["gene"] for r in ivw}==set(GENES)
    assert len(ivw)==108 and len(coloc)==54 and len(liver)==18 and len(hp)==6
    assert len(finn)==36 and len(anchors)==15
    assert {(r["gene"],r["platform"]) for r in coloc}=={(r["gene"],r["platform"]) for r in liver}
    for r in coloc+liver:
        if r["pp_h4"] and r["pp_h4"]!="NA":
            probs = [float(r[f"pp_h{i}"]) for i in range(5)]
            assert abs(sum(probs)-1)<1e-8 and all(0<=p<=1 for p in probs)
            assert (probs[4]>.8)==(r["passes"]=="TRUE")
    assert len(read(OUT/"evidence_ladder.csv"))==16
    assert {r["gene"] for r in read(OUT/"eqtl_liver_vs_LV.csv")}==set(GENES)
    return ivw,coloc,liver,hp,finn,assays


def run():
    ivw,coloc,liver,hp,finn,assays = combined()
    primary = {r["gene"]:r for r in read(OUT/"c1_stage2_entry.csv")}
    broad = {(r["gene"],r["platform"],r["outcome"]):r for r in ivw if r["model"]=="broad"}
    idx = {(r["gene"],r["platform"],r["outcome"]):r for r in coloc}
    c4 = {(r["gene"],r["platform"]):r for r in finn if r["model"]=="broad"}
    passed = [r for r in coloc if r["passes"]=="TRUE"]
    passed_liver = [r for r in liver if r["passes"]=="TRUE"]
    lines = [
        "# 阶段 2 分批执行与结果",
        "",
        "2026-12-03。25 份原始归档均通过官方大小与 MD5 核验。分析按三批推进，11 个阶段 1 命中蛋白共评估 18 个 assay。HP 另做排除 rs217184 的敏感性。阶段 1 主池 117、两个主要结局各自的 BH 家族 117 及 16 个入选名单均经过指纹复核。 [归档核验](阶段2_全部探针与下载状态.csv) · [阶段 1 入选依据](c1_stage2_entry.csv) · [证据阶梯](evidence_ladder.csv)",
        "",
        "## 冻结首选平台的阶段 2 结果",
        "",
        "多工具使用广义 IVW，单工具使用 Wald ratio。两个 HF 结局用 log OR。P 为阶段 2 名义值。FinnGen 一致性要求与 HERMES2 同号且点估计落入其 95% CI。下表按阶段 1 的首选平台列示。 [两个平台的完整 MR 与 MDE](c2_multisnp_results.csv) · [加权中位数与 MR-Egger](c2_robust_results.csv) · [逐平台 FinnGen 核对](c2_finngen_consistency.csv)",
        "",
        "| 批 | 蛋白 | 首选平台 | LV mass β（95% CI） | HERMES2 HF log OR（95% CI） | FinnGen HF 一致 |",
        "|---|---|---|---|---|---|",
    ]
    for i,genes in enumerate(BATCHES,1):
        for g in genes:
            p = primary[g]["platform"]
            lv,hf = (broad[g,p,y] for y in ("lv_mass","hermes"))
            c = {"consistent":"是","discordant":"否","not_evaluable":"无法判定"}[c4[g,p]["consistency"]]
            lines.append(f"| {i} | {g} | {PLATFORM[p]} | {interval(lv)} | {interval(hf)} | {c} |")
    unqualified = [f'{a["gene"]} {PLATFORM[a["platform"]]}' for a in assays.values() if a["n_candidates"]=="0"]
    if unqualified:
        lines += ["","以下已测 assay 在锁定阈值内无合格 cis 工具，MR 留空。"+ "、".join(unqualified)+"。"]
    lines += ["","## 位点证据","",
              f"三个结局共 {len(coloc)} 次共定位，其中 {len(passed)} 次 PP.H4 > 0.8。GTEx 肝脏共 {len(liver)} 次对比，{len(passed_liver)} 次 PP.H4 > 0.8。 [结局共定位完整表](c2_outcome_coloc.csv) · [肝脏共定位完整表](c2_liver_coloc.csv) · [F1 肝脏与左心室同位点方向](eqtl_liver_vs_LV.csv)",
              "","| 蛋白 | 平台 | 结局 | PP.H4 | 后验最高候选 |",
              "|---|---|---|---:|---|"]
    for r in passed:
        lines.append(f'| {r["gene"]} | {PLATFORM[r["platform"]]} | {LABEL[r["outcome"]]} | {num(r["pp_h4"],5)} | {r["top_shared_candidate"]} |')
    if passed_liver:
        lines += ["","通过肝脏共定位的配对及等位基因方向。",""]
        for r in passed_liver:
            match = "同号" if r["candidate_point_directions_agree"]=="TRUE" else "异号"
            lines.append(f'- {r["gene"]} {PLATFORM[r["platform"]]}，PP.H4={num(r["pp_h4"],5)}，后验最高候选 {r["candidate_rsid"]}，效应 {match}。')
    else:
        lines += ["","本轮没有达到预设阈值的血浆 pQTL–肝脏 eQTL 共定位。"]
    freezes = {r["gene"]:r for r in read(OUT/"c1_stage1_leads.csv")}
    shifted = [a for (g,p),a in assays.items() if g!="HP" and p==freezes[g]["platform"] and
               abs(int(a["pos"])-int(freezes[g]["pos_hg38"]))>500000]
    for a in shifted:
        original = freezes[a["gene"]]
        lines += ["",f'{a["gene"]} 的阶段 2 首选 assay 共定位中心为 {a["lead_snp"]}（GRCh38 {a["pos"]}）。'
                  f'阶段 1 冻结位点 {original["lead_snp"]}（{original["pos_hg38"]}）在本窗口之外。'
                  "该共定位结果对应完整统计的领头区间。"]
    distinct = [r for r in coloc if r["posterior_pattern"]=="probable_distinct_signals"]
    lines += ["",f"共定位表另标记了 {len(distinct)} 个 PP.H3>0.8 的配对，提示暴露和结局位点可能由不同变异驱动。",
              "","PP.H4 衡量所给区域和先验下的共享遗传信号。HERMES2 包含 UKB 和 deCODE，跨平台同向结果按可能部分样本重叠处理。领头 SNP 的错义与可能表位效应在 assay 级别登记。 [完整 cis 工具及 P7 审计](c2_cis_iv_availability.csv) · [样本重叠记录](sample_overlap.md)",
              "","## SELENOP 与 HP","",
              "SELENOP 的完整 UKB-PPP 统计保留了 HF 正向估计和 FinnGen 区间一致性。HERMES2 HF 的 PP.H4 为 0.206，肝脏 PP.H4 为 0.0345。 [SELENOP 补充报告](selenop_supplement.md)",
              "","HP 排除 rs217184 后的广义 IVW 结果如下。","",
              "| 结局 | SNP 数 | β（95% CI） | 名义 P |", "|---|---:|---|---:|"]
    for r in hp:
        if r["model"]=="broad":
            lines.append(f'| {LABEL[r["outcome"]]} | {r["k"]} | {interval(r)} | {num(r["p"])} |')
    lines += ["", "HP 单平台且该区域有结构变异与检测风险。五个锚定蛋白仍沿用冻结领头 SNP 的 MDE。 [HP 完整敏感性](c2_hp_ivw.csv) · [锚定 MDE](mde_table.csv)",
              "", "## 运行口径", "",
              "- 暴露工具按基因锚定区间 ±1 Mb、P<5×10⁻⁸、F>10，LD 用 GRCh38 1000 Genomes EUR 503 人。每个 assay 独立选择工具，主要 r²<0.1 为广义 IVW，r²<0.001 为严格敏感性。加权中位数与 MR-Egger 用至少 3 枚严格工具。",
              "- deCODE 发布 P 在多个强关联位点下溢。用暴露侧 Wald F 对 −log10(P)=Inf 的位点定序后复算阶段 2。ITIH1 与 ITIH3 的 deCODE 共定位窗口因领头位点校正而更新。阶段 1 的冻结工具、P 值和 BH 校正保持原记录。 [偏离日志](deviation_log.md)",
              "- 共定位使用各 assay 的暴露侧领头位点 ±500 kb。D1 和 D2 均用 coloc.abf，传入先验 10⁻⁴ / 10⁻⁴ / 10⁻⁵。对于 SNP 数使先验乘积达到 1 的配对，软件自动改为 1/(SNP 数+1)，实际值逐行记录。GTEx 肝脏统计来自 EMBL-EBI 导入的原发布 v8 数据。F1 按冻结 pQTL SNP 对齐肝脏与左心室等位基因。 [GTEx 原发布导入记录](https://www.ebi.ac.uk/eqtl/Release_notes/)",
              "- 多工具 MDE 用实际 MR SE，双侧 α=0.05、80% 功效。与 MDE 并列保留 MR 95% CI。样本重叠、工具异质性与单信号共定位假设均影响解释。"]
    (OUT/"c2_execution_status.md").write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    run()
