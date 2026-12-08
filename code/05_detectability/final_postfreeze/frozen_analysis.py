import csv
import math
from collections import Counter
from pathlib import Path
from statistics import median, quantiles


OUT = Path('outputs')
DEST = OUT / 'final_postfreeze'
GRID = (.05, .10, .20)
PRIORS = (1e-6, 3e-6, 1e-5, 3e-5, 1e-4)
ENDPOINTS = {'lv_mass': 'LV mass', 'hermes': 'HERMES2 HF'}
CAUSES = ('未检验', '名义显著', 'CI 完全界内且含零', 'CI 超界且含零')
POSTERIORS = [f'PP.H{i}' for i in range(5)]
CLASS_ORDER = ('共享', '不同变异', '信号弱', '后验分散')


def read(name):
    with (OUT / name).open(newline='') as file:
        return list(csv.DictReader(file))


def write(name, records):
    assert records
    with (DEST / name).open('w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=['analysis_status', *records[0]])
        writer.writeheader()
        writer.writerows(dict(analysis_status='冻结后补充',**r) for r in records)


def value(field):
    return None if field in ('', 'NA', None) else float(field)


def effects():
    stage = read('mr_main_results.csv')
    assert len(stage) == len({r['gene'] for r in stage}) == 117
    mde = {(r['gene'], r['outcome_label']): r for r in read('mde_frozen117_keylabels.csv')}
    assert len(mde) == 234
    intervals, counts, cdf = [], [], []
    for key, outcome in ENDPOINTS.items():
        hf = key == 'hermes'
        endpoint_rows = []
        for r in stage:
            power = mde[r['gene'],outcome]
            b, se, lo, hi, p, fdr = [value(r[f'{key}_{x}']) for x in ('beta','se','ci_low','ci_high','p','fdr')]
            detectable = b is not None
            assert detectable == (power['testability'] == '可检验') == (r[f'{key}_harmonization'] == 'retained')
            significance = None if not detectable else (lo <= 0 <= hi) is False
            if detectable:
                assert significance == (p < .05)
                assert math.isclose(float(power['one_snp_wald_se']),se,rel_tol=1e-11)
                assert math.isclose(float(power['mde_absolute']),float(power['z_exact'])*se,rel_tol=1e-11)
            ratio = lambda x: math.exp(x) if hf and x is not None else None
            entry = dict(gene=r['gene'],platform=r['platform'],assay=r['assay'],lead_snp=r['lead_snp'],outcome=outcome,
                         testability=power['testability'],reason=r[f'{key}_harmonization'],beta=b,se=se,ci_low=lo,ci_high=hi,
                         outcome_unit=power['outcome_scale'],exposure_unit=power['exposure_scale'],OR=ratio(b),OR_low=ratio(lo),OR_high=ratio(hi),
                         p_nominal=p,bh_fdr=fdr,nominal_significant=significance,bh_significant=None if fdr is None else fdr<.05,
                         mde=value(power['mde_absolute']),mde_OR_up=value(power['hf_mde_or_increase']),
                         mde_OR_down=value(power['hf_mde_or_decrease']),alpha=power['alpha_two_sided'],power=power['power'])
            for d in GRID:
                cut = math.log1p(d) if hf else d
                inside = None if not detectable else lo >= -cut and hi <= cut
                whole_outside = None if not detectable else hi < -cut or lo > cut
                idx = f'{int(100*d)}pct'
                entry[f'ci_inside_{idx}'] = inside
                entry[f'ci_wholly_beyond_{idx}'] = whole_outside
                entry[f'category_{idx}'] = CAUSES[0 if not detectable else 1 if significance else 2 if inside else 3]
            endpoint_rows.append(entry)
        intervals.extend(endpoint_rows)
        for d in GRID:
            cut = math.log1p(d) if hf else d
            idx = f'{int(100*d)}pct'
            ns = Counter(x[f'category_{idx}'] for x in endpoint_rows)
            inside = sum(x[f'ci_inside_{idx}'] is True for x in endpoint_rows)
            over = sum(x[f'ci_inside_{idx}'] is False for x in endpoint_rows)
            assert sum(ns.values()) == inside + over + ns[CAUSES[0]] == 117
            counts.append(dict(outcome=outcome,scenario_percent=int(100*d),cut_beta=cut,near_zero_or_low=math.exp(-cut) if hf else None,
                               near_zero_or_high=math.exp(cut) if hf else None,denominator=117,untestable=ns[CAUSES[0]],
                               nominal_sig=ns[CAUSES[1]],ci_inside_overlaps_zero=ns[CAUSES[2]],ci_over_overlaps_zero=ns[CAUSES[3]],
                               all_ci_inside=inside,all_ci_over=over,all_ci_wholly_outside=sum(x[f'ci_wholly_beyond_{idx}'] is True for x in endpoint_rows),
                               frozen_bh_significant=sum(x['bh_significant'] is True for x in endpoint_rows)))
        records = sorted((x for x in endpoint_rows if x['mde'] is not None), key=lambda x:(x['mde'],x['gene']))
        for n,r in enumerate(records,1):
            cdf.append(dict(outcome=outcome,gene=r['gene'],mde=r['mde'],plot_value=math.expm1(r['mde']) if hf else r['mde'],
                            rank=n,n_testable=len(records),n_untestable=117-len(records),n_total=117,cdf_all=n/117,cdf_testable=n/len(records)))
    write('a1_effect_ci_117.csv', intervals)
    write('a1_scenario_counts.csv', counts)
    write('a1_mde_cumulative.csv', cdf)
    return counts,cdf


def category(p):
    return CLASS_ORDER[0 if p[4]>.8 else 1 if p[3]>.8 else 2 if sum(p[:3])>.8 else 3]


def coloc():
    frozen = read('c2_coloc_54_posteriors.csv')
    assert len(frozen) == len({tuple(r[k] for k in ('gene','platform','assay','outcome')) for r in frozen}) == 54
    rows, sensitivity = [], []
    for r in frozen:
        p = [float(r[k]) for k in POSTERIORS]
        assert all(0<=v<=1 for v in p) and abs(sum(p)-1)<1e-10
        leading = max(range(5),key=p.__getitem__)
        rows.append(dict(r, grouping=category(p), top_single_hypothesis=f'H{leading}', top_single_PP=p[leading]))
        if r['gene'] not in ('MST1','APOH'):
            continue
        prior0 = float(r['p12_effective'])
        n = int(r['n_snps'])
        for prior in PRIORS:
            p_eff = 1/(n+1) if prior*n>=1 else prior
            weight = p[:4] + [p[4]*p_eff/prior0]
            posterior = [w/sum(weight) for w in weight]
            if prior == 1e-5:
                assert abs(p_eff-prior0)<1e-14 and all(abs(a-b)<1e-10 for a,b in zip(p,posterior))
            summary = {k:r[k] for k in ('gene','platform','assay','outcome','n_snps','p1_effective','p2_effective')}
            sensitivity.append(dict(summary,p12_requested=prior,p12_effective=p_eff,**dict(zip(POSTERIORS,posterior)),grouping=category(posterior)))
    write('a2_coloc_classes_54.csv', rows)
    write('a2_mst1_apoh_p12_sensitivity.csv', sensitivity)
    assert len(sensitivity)==5*sum(r['gene'] in ('MST1','APOH') for r in rows)
    return rows,sensitivity


def funnel():
    locked = {r['gene']:r for r in read('list_locked.csv')}
    objective = {r['gene'] for r in read('list_objective.csv')}
    anchors = {r['gene'] for r in read('list_anchor.csv')}
    main = {r['gene']:r for r in read('c1_stage1_leads.csv')}
    p8 = {r['gene']:r for r in read('p8_pool_assignment.csv')}
    eqtl = {r['gene']:r for r in read('iv_eqtl_fallback.csv')}
    stage_a = {(r['gene'],r['platform']):r for r in read('iv_availability.csv')}
    fallback = {'APOC4','LIPC','MASP2','ORM2','PROZ'}
    assert len(locked)==len(objective)==141 and set(locked)==objective|anchors
    assert len(main)==117 and set(main)<=set(locked) and not fallback & set(main)
    assert len(anchors)==7 and len(anchors & set(main))==6
    assert {g for g,r in p8.items() if r['p8_assignment']=='main'}=={g for g in main if g in p8}
    ledger=[]
    for g,r in locked.items():
        a={platform:stage_a[g,platform] for platform in ('deCODE','UKB_PPP')}
        e=eqtl.get(g,{})
        p=p8.get(g,{})
        if g in main:
            status='main_p8' if p else 'main_stage_A'
            reason='P8 完整统计确认合格 cis-pQTL' if p else '论文暴露资料已确认合格 cis-pQTL'
        elif g in fallback:
            status='supplement_eqtl'
            assert e.get('pool_assessment')=='eqtl_only_confirmed'
            reason='无合格蛋白工具，已确认 GTEx 肝脏 eQTL'
        elif p:
            assert p['p8_assignment']=='excluded'
            status='excluded_p8'
            reason='P8 在已测平台完整 cis 中无达标蛋白工具，GTEx 肝脏 eQTL 未达阈值'
        else:
            status='excluded_stage_A'
            unavailable=all(v['assessment']=='not_on_platform' for v in a.values())
            reason=('deCODE 与 UKB-PPP 均未测' if unavailable else '阶段 A 两平台无合格 cis-pQTL')+'，GTEx 肝脏 eQTL 未达阈值'
        ledger.append(dict(gene=g,ensembl_id=r['ensembl_id'],objective=g in objective,anchor=g in anchors,final_status=status,reason=reason,
                           stage_A_decode=a['deCODE']['assessment'],stage_A_ukb_ppp=a['UKB_PPP']['assessment'],
                           final_decode_cis=p.get('decode_cis_status',''),final_ukb_ppp_cis=p.get('ukb_ppp_cis_status',''),
                           gtex_liver_status=p.get('gtex_liver_eqtl_status',e.get('eqtl_status','')),
                           min_gtex_liver_p=e.get('gtex_best_nominal_p',''),main_assay=main.get(g,{}).get('assay',''),
                           main_lead=main.get(g,{}).get('lead_snp',''),supplement_lead=e.get('lead_snp','') if g in fallback else ''))
    assert Counter(x['final_status'] for x in ledger)=={'main_stage_A':112,'main_p8':5,'supplement_eqtl':5,'excluded_p8':7,'excluded_stage_A':12}
    write('a3_funnel_all_141.csv',ledger)
    write('a3_excluded_19.csv',[r for r in ledger if r['final_status'].startswith('excluded')])
    write('a3_anchor_status.csv',[r for r in ledger if r['anchor']])
    return ledger


def report(counts,cdf,post,sensitivity,ledger):
    doc=['# A 零新数据复核｜冻结后补充','',
         '使用冻结阶段 1 结果、工具、MDE 和原 54 条共定位。两个主要结局分别保留 117 个蛋白。', '',
         '## A1 效应界定与检出能力','',
         'LV mass 界值为逆正态化表型 SD；HF 为对称 log-odds，OR 区间为 [1/(1+d), 1+d]。暴露单位为每增加 1 个逆正态化蛋白丰度 SD。下列四列互斥，名义显著优先归类。各情景仅比较区间精度和效应范围。','',
         '| 结局 | 情景 | CI 完全界内且含零 | CI 超界且含零 | 名义显著 | 不可检验 |', '|---|---:|---:|---:|---:|---:|']
    for r in counts:
        doc.append(f"| {r['outcome']} | {r['scenario_percent']}% | {r['ci_inside_overlaps_zero']} | {r['ci_over_overlaps_zero']} | {r['nominal_sig']} | {r['untestable']} |")
    doc+=['','下表独立核对所有可估计 CI 的位置，允许和名义显著重叠。至少一端超界包含区间完全位于同一侧界外的情形。','',
          '| 结局 | 情景 | 全部 CI 完全界内 | 全部 CI 至少一端超界 | CI 完全在同一侧界外 | 冻结 BH < 0.05 |','|---|---:|---:|---:|---:|---:|']
    for r in counts:
        doc.append(f"| {r['outcome']} | {r['scenario_percent']}% | {r['all_ci_inside']} | {r['all_ci_over']} | {r['all_ci_wholly_outside']} | {r['frozen_bh_significant']} |")
    doc+=['','MDE 用双侧 α=0.05 与 80% 功效，按原一阶 Wald SE 的精确正态功效解。曲线分母为 117；无 MDE 的蛋白单列。']
    for outcome in ENDPOINTS.values():
        subset=[r for r in cdf if r['outcome']==outcome]
        xs=[r['mde'] for r in subset]; q=quantiles(xs,n=4,method='inclusive')
        unit='SD' if outcome=='LV mass' else 'log-odds'
        extra='' if outcome=='LV mass' else f'，中位 MDE 对应 OR {math.exp(median(xs)):.3f}／{math.exp(-median(xs)):.3f}'
        doc.append(f"- {outcome} 可检验 {len(xs)}/117。MDE 中位数 {median(xs):.4f} {unit}（IQR {q[0]:.4f}–{q[2]:.4f}）{extra}。")
    doc+=['','[逐蛋白 CI 明细](a1_effect_ci_117.csv) · [情景统计](a1_scenario_counts.csv) · [MDE 累计曲线](a1_mde_cumulative.pdf) · [曲线数据](a1_mde_cumulative.csv)',
          '', '## A2 共定位分类与 p12 敏感性','',
          '共享和不同变异分别用 PP.H4 > 0.8、PP.H3 > 0.8；信号弱用 PP.H0–H2 合计 > 0.8；余为后验分散。','',
          '| 比较 | 共享 | 不同变异 | 信号弱 | 后验分散 |','|---|---:|---:|---:|---:|']
    for group in ('all',*sorted({r['outcome'] for r in post})):
        n=Counter(r['grouping'] for r in post if group in ('all',r['outcome']))
        doc.append('| '+('合计' if group=='all' else group)+' | '+' | '.join(str(n[x]) for x in CLASS_ORDER)+' |')
    doc+=['','敏感性只动 p12，保持各配对的原变异、样本、窗口、其他先验和 BF。冻结基准 p12=1e−5 已复现。','',
          '| 基因 | 平台 | 配对 | H4，1e−6 | H4，3e−6 | H4，1e−5 | H4，3e−5 | H4，1e−4 |','|---|---|---|---:|---:|---:|---:|---:|']
    for k in dict.fromkeys((r['gene'],r['platform'],r['outcome']) for r in sensitivity):
        vals=[r['PP.H4'] for r in sensitivity if (r['gene'],r['platform'],r['outcome'])==k]
        assert len(vals)==len(PRIORS)
        doc.append('| '+' | '.join(k)+' | '+' | '.join(f'{v:.4g}' for v in vals)+' |')
    doc+=['','[54 条堆叠图](a2_coloc_stacked_54.pdf) · [分类明细](a2_coloc_classes_54.csv) · [先验敏感性全部 H0–H4](a2_mst1_apoh_p12_sensitivity.csv)',
          '', '## A3 暴露漏斗','',
          '141 个锁定基因已包含全部 7 个原锚定。阶段 A 确认 112 个主池、5 个组织转录层补充池，12 个待定、12 个已排除。P8 将 5 个待定归入主池、7 个排除。最终为 **117 主池 + 5 补充池 + 19 排除**。','',
          '| 锚定基因 | 最终归池 | 依据 |','|---|---|---|']
    for r in ledger:
        if r['anchor']:
            doc.append(f"| {r['gene']} | {'主池' if r['final_status'].startswith('main_') else '排除'} | {r['reason']} |")
    doc+=['','[141 个逐基因底账](a3_funnel_all_141.csv) · [19 个逐基因排除原因](a3_excluded_19.csv) · [数据来源](a3_data_sources.csv) · [样本重叠矩阵](a3_overlap_matrix.csv) · [逐对判定依据](a3_overlap_pair_details.csv)']
    (DEST/'a_zero_new_data.md').write_text('\n'.join(doc)+'\n')


if __name__=='__main__':
    counts,cdf=effects()
    rows,sensitivity=coloc()
    ledger=funnel()
    report(counts,cdf,rows,sensitivity,ledger)
    print('Scenario, posterior and funnel rows:',len(counts),len(rows),len(ledger))
