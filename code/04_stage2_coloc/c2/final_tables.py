"""Export the final posterior interpretations, strict MR, and the evidence tiers."""
from collections import Counter
from pathlib import Path
from math import isclose

from prepare_cis_mr import read, write

OUT = Path('outputs')
LABELS = {0: '两侧区域信号均弱', 1: 'pQTL 有区域信号，结局区域信号弱',
          2: '结局有区域信号，pQTL 区域信号弱'}


def posterior_class(pp):
    assert len(pp)==5 and isclose(sum(pp), 1, abs_tol=1e-10)
    if pp[4]>.8:
        return '共享变异', '共享遗传信号'
    if pp[3]>.8:
        return '变异不同', '两性状均有关联，支持不同变异'
    if sum(pp[:3])>.8:
        return '信号弱', LABELS[max(range(3), key=pp.__getitem__)]
    return '后验未定', '现有后验不足以明确分到其他三档'


def posteriors():
    rows = read(OUT/'c2_outcome_coloc.csv')
    assert len(rows)==54 and set(Counter(r['outcome'] for r in rows).values())=={18}
    names = [f'PP.H{i}' for i in range(5)]
    result = []
    for row in rows:
        pp = [float(row[f'pp_h{i}']) for i in range(5)]
        assert (row['passes']=='TRUE') == (pp[4]>.8)
        label, detail = posterior_class(pp)
        out = {names[int(k[-1])] if k.startswith('pp_h') else k: v for k,v in row.items()}
        result.append(dict(out, pp_h0_h1_h2_total=format(sum(pp[:3]), '.15g'),
                           interpretation=label, interpretation_detail=detail))
    write(OUT/'c2_coloc_54_posteriors.csv', result)
    print(Counter((r['outcome'], r['interpretation']) for r in result))


def strict():
    keep = {'APOH', 'MST1'}
    leads = {(r['gene'],r['platform'],r['assay']): r for r in read(OUT/'c2_cis_iv_availability.csv')
             if r['gene'] in keep}
    hf = {(r['gene'],r['platform'],r['assay']): r for r in read(OUT/'c2_finngen_consistency.csv')
          if r['gene'] in keep and r['model']=='strict'}
    frozen = {r['gene']: r for r in read(OUT/'c1_stage1_leads.csv') if r['gene'] in keep}
    by_site = {('APOH','66214462'):'rs1801689',('MST1','49640874'):'rs2172252',
               ('MST1','49674864'):'rs11130213'}
    rows = []
    for row in read(OUT/'c2_multisnp_results.csv'):
        if row['gene'] not in keep or row['model']!='strict':
            continue
        gene = row['gene']
        key = (gene,row['platform'],row['assay'])
        lead = leads[key]
        comparator = hf[key]
        rows.append(dict(row, strict_r2_cutoff='0.001', n_protein_eligible=lead['n_iv_r2_lt_0_001'],
                         stage2_lead_snp=by_site[gene,lead['pos']],
                         stage2_lead_position_grch38=':'.join(lead[k] for k in ('chr','pos','ref','alt')),
                         stage2_lead_same_gene_missense=lead['same_gene_missense'],
                         stage2_lead_protein_change='p.Cys325Gly' if gene=='APOH' else '',
                         stage2_lead_effect_allele=lead['lead_ea'], stage2_lead_beta=lead['lead_beta'],
                         stage1_frozen_snp=frozen[gene]['lead_snp'],
                         stage1_frozen_same_gene_missense=frozen[gene]['lead_same_gene_missense'],
                         stage2_assay_risk=lead['assay_risk'],
                         strict_FinnGen_hf_consistency=comparator['consistency'] if row['outcome']!='lv_mass' else ''))
    assert len(rows)==12 and all(int(r['k'])>1 for r in rows)
    write(OUT/'c2_apoh_mst1_strict.csv', rows)


def tiers():
    rows = read(OUT/'evidence_ladder.csv')
    assert len(rows)==16 and len({r['gene'] for r in rows})==16
    coloc = read(OUT/'c2_outcome_coloc.csv')
    coloc_hf = {(r['gene'],r['platform'],r['assay']) for r in coloc
                if r['outcome']=='hermes' and float(r['pp_h4'])>.8}
    finngen = {(r['gene'],r['platform'],r['assay']) for r in read(OUT/'c2_finngen_consistency.csv')
               if r['model']=='broad' and r['consistency']=='consistent'}
    matched = coloc_hf & finngen
    tiers = []
    for r in rows:
        gene = r['gene']
        platforms = [p for g,p,a in sorted(matched) if g==gene]
        hf = r['stage1_HERMES2_FDR_pass']=='✓'
        lv = r['stage1_LV_mass_FDR_pass']=='✓'
        if hf and platforms:
            tier, label = 'A', 'HF 共定位且同一 assay 通过 FinnGen HF 一致性'
        elif (hf and r['stage2_HERMES2_coloc']=='✓') or (lv and r['stage2_LV_mass_coloc']=='✓'):
            tier, label = 'B', '主结局共定位通过，A 档条件未齐'
        elif hf or lv:
            tier, label = 'C', '主结局初筛 FDR 通过，共定位未通过'
        else:
            assert r['batch']=='anchor_MDE'
            tier, label = 'D', '预设锚定蛋白，MDE'
        tiers.append(dict(tier=tier, tier_evidence=label,
                          matched_HF_assay_platforms='|'.join(platforms), **r))
    tiers.sort(key=lambda x:x['tier'])
    assert Counter(r['tier'] for r in tiers)=={'A':1,'B':1,'C':9,'D':5}
    write(OUT/'evidence_tiers.csv', tiers)


if __name__ == '__main__':
    posteriors()
    strict()
    tiers()
