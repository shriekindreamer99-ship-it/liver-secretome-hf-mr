"""Render the completed T2 table and confirm the archived adjudication rules."""
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

ROOT=Path('work/postfreeze_estimates')
OUT=Path('outputs')


def read(name):
    with name.open(newline='') as f:return list(csv.DictReader(f))


def optional(x):
    return f'{float(x):.5g}' if x not in (None,'') else '—'


def lse(values):
    top=max(values)
    return top+math.log(sum(math.exp(v-top) for v in values))


def abf(b,se):
    b,se=float(b),float(se)
    v,w=se**2,.15**2
    fraction=w/(w+v)
    return .5*(math.log(v/(v+w))+fraction*(b/se)**2)


def independent_pp(examples,row):
    x=[abf(r['bx'],r['sx']) for r in examples]
    y=[abf(r['be'],r['se']) for r in examples]
    pair=[a+b for a,b in zip(x,y)]
    l1,l2,l4=map(lse,(x,y,pair))
    l3=l1+l2+math.log(-math.expm1(min(-1e-16,l4-l1-l2)))
    p1,p2,p12=map(float,(row[k] for k in ('p1_effective','p2_effective','p12_effective')))
    evidence=[0.,l1+math.log(p1),l2+math.log(p2),l3+math.log(p1*p2),l4+math.log(p12)]
    denominator=lse(evidence)
    probs=[math.exp(z-denominator) for z in evidence]
    assert all(math.isclose(p,float(row[f'pp_h{i}']),rel_tol=1e-8,abs_tol=1e-10) for i,p in enumerate(probs))
    assert examples[pair.index(max(pair))]['snp']==row['top_shared_candidate']


def report():
    source=json.loads((ROOT/'marginal_download.json').read_text())
    meta={r['gene']:r for r in json.loads((ROOT/'broadaway_extraction.json').read_text()).values()}
    rows=read(OUT/'t2_broadaway_apoh_mst1_coloc.csv')
    groups=defaultdict(list)
    for r in read(ROOT/'broadaway_coloc_input.csv'):
        groups[r['gene'],r['platform'],r['assay']].append(r)
    assert len(rows)==4 and {r['gene'] for r in rows}=={'APOH','MST1'}
    for r in rows:
        if r['status']!='eligible':
            assert r['interpretation']=='该数据无法检验' and all(not r[f'pp_h{i}'] for i in range(5))
            continue
        pp=[float(r[f'pp_h{i}']) for i in range(5)]
        expected='与肝脏 eQTL 共享' if pp[4]>.8 else '不同变异' if pp[3]>.8 else '后验未定'
        assert math.isclose(sum(pp),1,abs_tol=1e-10) and expected==r['interpretation']
        matched=groups[r['gene'],r['platform'],r['assay']]
        assert len(matched)==int(r['n_shared'])>=100
        independent_pp(matched,r)
    lines=['# T2 Broadaway 肝脏 eQTL 与 APOH／MST1', '',
           f'只下载了 Zenodo v2 边际汇总统计包，共 {source["size"]:,} 字节，与发布 MD5 `{source["md5"]}` 一致。源数据为 GRCh37，最多 1,183 人，逐变异 N 随覆盖改变。只输出 APOH 和 MST1 的指定区域。 [论文](https://doi.org/10.1016/j.ajhg.2024.07.017) · [Zenodo 发布](https://zenodo.org/records/20433104)', '',
           '按跑前规则核对同版作者独立信号索引与完整基因边际统计。逐点唯一转换到 GRCh38，并从锁定的逐 assay ±500 kb 窗口协调 SNV。`coloc.abf` 使用边际统计和原先验。PP.H4 > 0.8 标共享，PP.H3 > 0.8 标不同变异；无显著 eQTL 或有效区域统计不足时记录无法检验。 [偏离日志](deviation_log.md)', '',
           '| 基因 | GRCh37 区域 | 基因全部 cis 记录 | 区域记录 | 基因最小 P | P≤1×10⁻⁵ 的边际记录数 | 作者 ST3 独立信号数 |',
           '|---|---|---:|---:|---:|---:|---:|']
    author_counts={r['gene']:r['n_author_ST3_signals'] for r in rows}
    for g in ('APOH','MST1'):
        a=meta[g]; left,right=a['range_grch37']; p=a['min_gene_p']['p'] if a['min_gene_p'] else None
        lines.append(f"| {g} | chr{a['chrom']}:{left:,}–{right:,} | {a['gene_rows']:,} | {a['region_rows']:,} | {optional(p)} | {a['n_gene_nominal_p_lte_1e_5']} | {author_counts[g] or '—'} |")
    lines.extend(['','| 基因 | 暴露平台 | 共享 SNP 数 | PP.H3 | PP.H4 | 判读 |',
                  '|---|---|---:|---:|---:|---|'])
    why={'no_significant_eQTL':'，无达到判读门槛的 eQTL','no_eQTL_data':'，未找到基因覆盖',
         'insufficient_shared_SNPs':'，共享 SNP 少于 100','eligible':''}
    for r in rows:
        lines.append(f"| {r['gene']} | {r['platform']} | {r['n_shared']} | {optional(r['pp_h3'])} | {optional(r['pp_h4'])} | {r['interpretation']+why[r['status']]} |")
    if not all(v!='' for v in author_counts.values()):
        lines.extend(['','作者独立信号索引未取得，按预先登记的边际 P≤1×10⁻⁵ 门槛执行。'])
    else:
        lines.extend(['','作者 ST3 独立信号索引为同版的 `Liver_eQTL_Meta_Leads_ST3_20240530.tsv`，完整校验其字节数，并仅存档两个目标基因的条目。'])
        author=json.loads((ROOT/'broadaway_target_lead_metadata.json').read_text())
        for gene, signals in author['targets'].items():
            if len(signals)>1:
                labels='、'.join(r['rsid'] for r in signals)
                lines.append(f'{gene} 在作者索引中有 {len(signals)} 个独立信号（{labels}）。本表按锁定的边际单信号模型判读，次级信号未单独分离。')
    lines.extend(['','[完整 PP.H0–H4 与有效先验](t2_broadaway_apoh_mst1_coloc.csv) · [APOH 原始区域](../work/postfreeze_estimates/APOH_broadaway_grch37.tsv) · [MST1 原始区域](../work/postfreeze_estimates/MST1_broadaway_grch37.tsv)'])
    (OUT/'t2_broadaway_apoh_mst1_coloc.md').write_text('\n'.join(lines)+'\n')
    print(f'{len(rows)} audited rows; independently verified all tested posteriors; archive ID {source["dataset"]}')


if __name__=='__main__':report()
