import csv
import math
from pathlib import Path

OUT=Path('outputs/final_addendum')


def read(name):
    with (OUT/name).open(newline='') as file:
        return list(csv.DictReader(file))


def short(value,digits=4):
    return f'{float(value):.{digits}f}' if value not in (None,'') else '—'


def probability(row):
    if row['p']:
        return f'{float(row["p"]):.3g}'
    if row['neg_log10_p']:
        base=-float(row['neg_log10_p']); expo=math.floor(base)
        return f'{10**(base-expo):.3g}×10^({expo})'
    return '—'


def report():
    priors=read('mst1_t2_p12_sensitivity.csv')
    cal=read('dll1_enpep_stage2_calibration.csv')
    lipids=read('pan_lipid_reference_results.csv')
    assert len(priors)==10 and len(cal)==2 and len(lipids)==5
    text=['# 最后一轮收尾｜冻结后补充','',
          '范围限于用户在 2026-12-04 追加的四项。原主池、主要结局 BH 及证据分档维持冻结。 [结果前规则](../deviation_log.md)','',
          '## 54 次共定位重绘','',
          '图中原“信号弱”改显示为“仅蛋白侧信号”。原分组依据仍为 PP.H0+PP.H1+PP.H2 > 0.8，16 条中 13 条实际 PP.H1 > 0.8；其余三条为 APOA2 deCODE 的 H0 主导条目，图中标 †。PP.H0–H4 数值均沿用原记录。 [新版堆叠图](a2_coloc_stacked_54.pdf) · [逐行分类](coloc_classes_54_relabelled.csv)','',
          '## MST1 T2 肝脏 eQTL 的五档先验','',
          '固定 Broadaway 2024 Zenodo v2 肝脏 eQTL 边际数据、匹配 SNP、逐 assay 窗口和其他两个先验。deCODE 匹配 1,133 枚 SNP，UKB-PPP 匹配 1,248 枚。两个较低 p12 档均未达共享或不同变异阈值。基准及两档较高先验下两平台均达共享阈值。对先验敏感，且边际单信号模型没有分解作者报告的其他独立 eQTL。 [全部后验](mst1_t2_p12_sensitivity.csv) · [原 T2](../t2_broadaway_apoh_mst1_coloc.md)','',
          '| p12 | deCODE H3 | deCODE H4 | UKB-PPP H3 | UKB-PPP H4 |','|---:|---:|---:|---:|---:|']
    left=[x for x in priors if x['platform']=='deCODE'];right=[x for x in priors if x['platform']=='UKB_PPP']
    for d,u in zip(left,right):
        assert d['p12_requested']==u['p12_requested']
        text.append(f"| {float(d['p12_requested']):.0e} | {short(d['pp_h3'])} | {short(d['pp_h4'])} | {short(u['pp_h3'])} | {short(u['pp_h4'])} |")
    text+=['','## DLL1／ENPEP 心衰流程校准','',
           '仅处理这两个已通过阶段 1 的 UKB-PPP 欧裔 discovery assay。找回条件为阶段 1 方向一致且名义 P<0.05，且阶段 2 PP.H4>0.8。与 HERMES2 的 UKB 来源可能部分重叠。', '',
           '| 蛋白 | 阶段 1 OR | 阶段 1 P | 阶段 2 r²<0.1 工具数／OR | r²<0.001 工具数／OR | PP.H4 | 判定 |','|---|---:|---:|---:|---:|---:|---|']
    for r in cal:
        broad=f"{r['broad_k']}／{short(r['broad_or'])}" if r['broad_k'] else '—'
        strict=f"{r['strict_k']}／{short(r['strict_or'])}" if r['strict_k'] else '—'
        text.append(f"| {r['gene']} | {short(r['stage1_or'])} | {short(r['stage1_p'])} | {broad} | {strict} | {short(r['pp_h4'])} | {r['calibration']} |")
    for r in cal:
        s=r['gene'].lower()
        mr,pp=f'c2_{s}_ivw.csv',f'c2_{s}_coloc.csv'
        if (OUT/mr).is_file() and (OUT/pp).is_file():
            text.extend(['',f"{r['gene']} 的完整估计与区间见 [阶段 2 MR]({mr})，共定位逐项后验见 [H0–H4]({pp})。"])
    pending=[r for r in cal if r['calibration']=='无法判定']
    for r in pending:
        text.append(f"\n{r['gene']}：{r['notes']}。 [官方文件](https://www.synapse.org/Synapse:{r['synapse_id']})")
    text+=['','[流程校准全表](dll1_enpep_stage2_calibration.csv)','','## 四个血脂参照和 HAMP','',
           '同版 Pan-UKB EUR IRNT 30870（TG）和 30780（LDL-C）按索引只取 chr1、chr11 四个窗口。四个冻结 SNP 均直接协调。Wald 效应以每升高 1 个标准化蛋白丰度 SD 对应的逆正态化血脂 SD 表达。deCODE 和 Pan-UKB 的已知来源队列不同。','',
           '| 配对 | 冻结 SNP | β（95% CI） | 双侧名义 P | 判定 |','|---|---|---:|---:|---|']
    for r in lipids:
        interval=f"{short(r['beta'],3)}（{short(r['ci_low'],3)}–{short(r['ci_high'],3)}）" if r['beta'] else '—'
        text.append(f"| {r['gene']} → {r['outcome']} | {r['snp']} | {interval} | {probability(r)} | {r['verdict']} |")
    text+=['','[配对结果与工具强度](pan_lipid_reference_results.csv) · [区域来源与字节校验](pan_lipid_regional_provenance.json)']
    (OUT/'addendum_report.md').write_text('\n'.join(text)+'\n')


if __name__=='__main__':report()
