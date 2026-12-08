"""Validate and summarize the separate frozen-outcome coverage audit."""
from collections import Counter,defaultdict
from pathlib import Path

from proxy_reference import OUT,ROOT,read,prepare
from harmonize import PALINDROMES


if __name__=='__main__':
    scope,_,_=prepare()
    result=read(OUT/'proxy_coverage_postfreeze.csv')
    trace=read(ROOT/'proxy_candidate_trace.csv')
    ref=read(ROOT/'proxy_reference_audit.csv')
    assert len(result)==27 and len(ref)==21
    assert all(r['coverage_contiguous']=='True' and r['reference_status']=='complete' for r in ref)
    key=lambda r:(r['gene'],r['outcome'])
    assert {key(r) for r in scope}=={key(r) for r in result}
    names={'lv_mass':'GCST90797578','hermes':'HERMES2_Pheno1_EUR'}
    grouped=defaultdict(list)
    for r in trace:
        grouped[(r['gene'],names[r['outcome']])].append(r)
        assert float(r['r2'])>=.8
        assert frozenset((r['ref'],r['alt'])) not in PALINDROMES
        assert 0<int(r['n_EUR'])<=503
    full_cis={r['gene']:r for r in ref}
    for r in result:
        candidates=grouped[key(r)]
        matching=[x for x in candidates if x['candidate_status']=='matched']
        assert len(candidates)==int(r['n_ref_proxy_candidates'])
        assert len(matching)==int(r['n_outcome_matching_proxy'])
        assert all(x['chrom']==full_cis[r['gene']]['chrom'] and
                   int(r['cis_start_grch38'])<=int(x['pos_grch38'])<=int(r['cis_end_grch38']) for x in candidates)
        if matching:
            lead=min(matching,key=lambda x:int(x['eur_rank']))
            assert r['coverage_status']=='覆盖已修复' and lead['selected']=='True'
            assert all(r[k]==lead[k] for k in ('proxy_rsid','pos_grch38','ref','alt','r2','outcome_se'))
            assert sum(x['selected']=='True' for x in candidates)==1
        else:
            assert r['coverage_status']!='覆盖已修复' and not r['r2'] and not r['proxy_rsid']
    status=Counter((r['outcome'],r['coverage_status']) for r in result)
    positives=[r for r in result if r['coverage_status']=='覆盖已修复']
    lines=['# 冻结后覆盖补充','',
           '逐项核对固定单 SNP MDE 分析中的 27 个不可检验蛋白–结局配对，涉及 21 个蛋白。使用 1000 Genomes NYGC 30× GRCh38 的 503 名 EUR 参考个体。代理 SNP 为 cis 区域内非回文双等位 SNV，需满足 r² ≥ 0.8，并在原结局文件有唯一可协调的等位基因对与有效效应、标准误。原冻结 BH 家族、MDE、证据分档沿用。 [规则日志](deviation_log.md) · [EUR 参考面板发布](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)','',
           '| 结局 | 待修复 | 覆盖已修复 | 无达标代理 | 达标代理未在结局匹配 | 参考缺 lead 或无变异 |',
           '|---|---:|---:|---:|---:|---:|']
    for label,name in [('LV mass',names['lv_mass']),('HERMES2 HF',names['hermes'])]:
        count=sum(n for (end,kind),n in status.items() if end==name)
        a,b,c=[status[name,x] for x in ('覆盖已修复','未找到满足条件的代理 SNP','合格代理未在结局匹配')]
        lines.append(f'| {label} | {count} | {a} | {b} | {c} | {count-a-b-c} |')
    lines.extend(['','代理匹配只证明结局文件中有可协调的代理位点。21 个 cis 窗口均验证 BGZF 连续覆盖，且找到全部冻结 lead。F9 和 SERPINA7 分别有 9 和 15 个达标代理，两个原结局文件的索引均缺少 X 染色体。代理的频率、r²、带符号 LD 相关系数和共同基因型数可在明细核对。','',
                  '| 覆盖已修复 | 结局 | 冻结位点 | 代理 SNP | EUR r² | EUR 共同基因型数 |',
                  '|---|---|---|---|---:|---:|'])
    for r in positives:
        ident=r['outcome_snp_id'] or r['proxy_rsid']
        lines.append(f"| {r['gene']} | {r['outcome']} | {r['frozen_lead']} | {ident} | {float(r['r2']):.4f} | {r['n_EUR']} |")
    lines.extend(['','[完整 27 项结果](proxy_coverage_postfreeze.csv) · [代理查询轨迹](../work/freeze_coverage/proxy_candidate_trace.csv) · [LD 参考窗口审计](../work/freeze_coverage/proxy_reference_audit.csv)'])
    (OUT/'proxy_coverage_postfreeze.md').write_text('\n'.join(lines)+'\n')
    print('counts:',status)
    print('matched:',[(r['gene'],r['outcome'],r['proxy_rsid'],r['r2']) for r in positives])
