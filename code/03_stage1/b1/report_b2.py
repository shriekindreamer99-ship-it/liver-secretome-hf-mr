import csv
from pathlib import Path
from collections import Counter

root=Path("work/b1")
out=Path("outputs")
def read(path, sep=","):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter=sep))

def fmt(v, n=3):
    return "—" if v in {"NA","",None} else format(float(v),f".{n}g")

rows=read(root/"b2.tsv","\t")
g={r["exposure"]:r for r in rows}
effects=read(out/"gate_univariable.csv")
variants=read(out/"gate_instruments.csv")
k={k:sum(r["exposure"].casefold()==k and r["harmonization"]=="retained" for r in variants) for k in g}
assert k=={i:int(x["k"]) for i,x in g.items()}
b2=rows[0]["b2_decision"]
assert all(r["b2_decision"]==b2 for r in rows)
decisions={
 "no_signal":("无信号，删除肝脂肪介导层及 F2","未启动 B3"),
 "pause_exploratory":("保留探索性，暂停并提交用户决定","未启动 B3"),
 "retain_liver_axis":("两套均通过，保留肝脂肪轴","按顺序进入 B3"),
 "Haas indeterminate: no B2 conclusion":("Haas 门槛不可评估，B2 无法判定","未启动 B3"),
}
result,b3=decisions[b2]
texts={"haas":"Haas MRI 肝脂肪（探索性）","nafld":"FinnGen R13 NAFLD（备份）"}
states={"pass":"通过","fail":"未通过","indeterminate":"不可判定"}
summary=[]
for kind in ("haas","nafld"):
    r=g[kind]
    summary.append(f'| {texts[kind]} | {r["k_pre_harmonization"]} → {r["k"]} | {fmt(r["marginal_F_min"])} | {fmt(r["marginal_F_mean"])} | {fmt(r["joint_F_EUR"])} | {fmt(r["ivw_p"])} | {fmt(r["wm_beta"])} | {states[r["gate"]]} |')
summary="\n".join(summary)
method_table=[]
labels={"IVW":"IVW","Weighted_median":"加权中位数","MR_Egger":"MR-Egger","Wald_ratio":"Wald ratio"}
for r in effects:
    if r["status"]=="estimated":
        ci=f'{fmt(r["beta"])}（{fmt(r["ci_low"])} 至 {fmt(r["ci_high"])}）'
        pv=fmt(r["p"])
    else:
        ci="不可估计" if r["status"]=="model_not_estimable" else "工具数不适用"
        pv="—"
    method_table.append(f'| {texts[r["exposure"]]} | {labels[r["method"]]} | {ci} | {pv} |')
method_table="\n".join(method_table)

details=[]
for kind in ("haas","nafld"):
    accepted=[r for r in variants if r["exposure"].casefold()==kind and r["harmonization"]=="retained"]
    rejected=[r for r in variants if r["exposure"].casefold()==kind and r["harmonization"]!="retained"]
    accepted_txt="、".join(f'{r["rsid"] if r["rsid"] not in {"","."} else r["variant_key"]}（F {fmt(r["f_marginal"])}）' for r in accepted)
    rejected_txt="、".join(f'{r["rsid"] if r["rsid"] not in {"","."} else r["variant_key"]}（{r["harmonization"]}）' for r in rejected)
    details.append(f'- {texts[kind]}保留的 SNP 为 {accepted_txt or "无"}。协调前入选、后未保留的 SNP 为 {rejected_txt or "无"}。')
details="\n".join(details)
basis = ("Haas 的 IVW 未达到预设 P 值门槛。" if g["haas"]["gate"]=="fail" else
         "Haas 通过。备份有足够工具但未通过。" if g["nafld"]["gate"]=="fail" else
         "Haas 通过。备份不可判定，保留探索性并暂停。" if b2=="pause_exploratory" else
         "Haas 与备份均通过预设门槛。" if b2=="retain_liver_axis" else
         "Haas 门槛缺少可判定的估计。")
report=f"""# 阶段 B1/B2 门槛报告

**B2 判定为{result}。** {basis}{b3}。分析结局为 Nicholls 欧洲祖裔未指数化 CMR LV mass（`GCST90797578`）。GWAS Catalog 登记样本量为 56,204，本次纳入的 16 条 SNP 记录均报 N=56,210。估计使用逐位点 beta 和 SE，样本量未用于估计。效应系数表示在结局 GWAS 的协变量调整及逆正态转换尺度上的变化。Haas 结果因 UKB 影像样本交集无法排除而保持探索性。 [LV mass 方法与登记](https://www.nature.com/articles/s41467-026-69982-0) · [Haas 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903759/) · [FinnGen R13](https://www.finngen.fi/en/finngen-data-freeze-13-results-now-available)

## 两套门槛和工具强度

| 暴露 | LD 筛选后 → 协调后 SNP | 最小单 SNP F | 平均单 SNP F | 联合 F，EUR | IVW P | 加权中位数 β | 门槛 |
|---|---:|---:|---:|---:|---:|---:|---|
{summary}

B1 为单暴露 MR，强度采用按效应等位基因对齐的 1000 Genomes EUR LD 矩阵计算的联合第一阶段汇总近似 F。FinnGen 的 FIN 亚组敏感性联合 F 为 {fmt(g["nafld"]["joint_F_FIN"])}，FIN 最大局部 r² 为 {fmt(g["nafld"]["max_R2_FIN"])}。备份暴露按 P2b 使用协调后 SNP 数及锁定的 EUR 联合 F 判定。

## B1 估计

| 暴露 | 方法 | β（95% CI） | 双侧 P |
|---|---|---:|---:|
{method_table}

Haas 的 β 按逆正态转换的 MRI 肝脂肪表型单位报告。FinnGen 的 β 按 NAFLD log-odds 单位报告，两者的效应大小分开解释。IVW 用乘性随机效应，加权中位数用 10,000 次 bootstrap，MR-Egger 的 CI 使用 t 分布。 [TwoSampleMR 方法实现](https://github.com/MRCIEU/TwoSampleMR/blob/master/R/mr.R)

## 工具与审计

{details}

结局通过 GWAS Catalog 同登记号的 GRCh38 索引文件逐位点提取。完整方法输出见 [gate_univariable.csv](gate_univariable.csv)，协调记录及每个工具的 F 值见 [gate_instruments.csv](gate_instruments.csv)。门槛在查看这些结果前已记录于 [run_log.md](run_log.md) 和 [deviation_log.md](deviation_log.md)。
"""
(out/"gate_summary.md").write_text(report,encoding="utf-8")
print(report)
