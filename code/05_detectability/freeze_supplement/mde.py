"""Calculate exact two-sided Wald MDE from the frozen lead and outcome SE."""
import csv
import hashlib
import math
import sys
from collections import Counter
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter

OUT = Path('outputs')
sys.path.insert(0, str(Path('work/c2').resolve()))
from anchors import ALPHA, POWER, META, minimum_standard_errors

ENDPOINTS = {'lv_mass': ('LV mass', 'Transformed LV mass'), 'hermes': ('HERMES2 HF', 'HF log-odds')}
TESTABLE = '可检验'
NO_IV = '无合格工具变量'
NO_OUTCOME = '结局缺位点或回文位点无法定向'


def load(name):
    with (OUT/name).open(newline='') as source:
        return list(csv.DictReader(source))


def frozen(name, expected):
    assert hashlib.sha256((OUT/name).read_bytes()).hexdigest() == expected
    return load(name)


def get_rows():
    leads = frozen('c1_stage1_leads.csv', 'cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030')
    harmonized = {(r['gene'],r['outcome']): r for r in load('c1_stage1_harmonization.csv')}
    main = {r['gene']:r for r in load('mr_main_results.csv')}
    assert len(leads)==len({r['gene'] for r in leads})==len(main)==117
    factor = minimum_standard_errors()
    rows = []
    for g in leads:
        gene = g['gene']
        instrument = bool(g['lead_snp'] and g['exposure_beta'] and float(g['exposure_beta']))
        for ep in ENDPOINTS:
            h = harmonized[gene,ep]
            assert h['lead_snp']==g['lead_snp'] and h['harmonization']==main[gene][f'{ep}_harmonization']
            reason = h['harmonization']
            retained = instrument and reason == 'retained'
            status = TESTABLE if retained else NO_OUTCOME if instrument else NO_IV
            abs_beta = abs(float(g['exposure_beta'])) if instrument else None
            outcome_se = float(h['se_outcome']) if retained else None
            wald_se = outcome_se / abs_beta if retained else ''
            mde = factor * wald_se if retained else ''
            if retained:
                assert math.isclose(wald_se,float(main[gene][f'{ep}_se']),rel_tol=1e-11)
            else:
                assert not instrument or reason in ('outcome_position_missing','palindrome_frequency_ambiguous'), reason
            rows.append(dict(gene=gene,platform=g['platform'],assay=g['assay'],lead_snp=g['lead_snp'],
                             outcome=META[ep][0],outcome_label=ENDPOINTS[ep][0],outcome_scale=ENDPOINTS[ep][1],
                             alpha_two_sided=ALPHA,power=POWER,z_exact=factor,pQTL_beta=g['exposure_beta'],
                             pQTL_first_stage_F=g['exposure_first_stage_f'],outcome_snp_se=outcome_se,
                             one_snp_wald_se=wald_se,mde_absolute=mde,
                             hf_mde_or_increase=math.exp(mde) if retained and ep=='hermes' else '',
                             testability=status,frozen_harmonization_status=reason))
    keys = {(r['gene'],r['outcome']):r for r in rows}
    for anchor in load('mde_table.csv'):
        key = (anchor['gene'],anchor['outcome'])
        if key not in keys:
            continue
        existing, new = anchor['observed_wald_mde_absolute'], keys[key]['mde_absolute']
        assert (not existing and not new) or math.isclose(float(existing),new,rel_tol=1e-11)
    assert len(rows)==len(keys)==234
    return rows


def plot(rows):
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                         'font.size':8.5,'pdf.fonttype':42,'svg.fonttype':'none',
                         'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':0.7})
    ink, teal, rust, gray = '#1a2832','#1f7581','#a15b37','#586670'
    fig = plt.figure(figsize=(7.2,4.75),facecolor='white')
    gs = fig.add_gridspec(2,2, left=.09,right=.97,top=.80,bottom=.08,hspace=.5,wspace=.31,height_ratios=[2.4,1.1])
    fig.text(.09,.938,'Detectability in the frozen 117-protein panel',fontsize=16,fontweight='bold',color=ink)
    fig.text(.09,.886,'Minimum detectable absolute effect  |  two-sided α = 0.05  |  80% power',color=gray,fontsize=9)
    for col,(title,scale) in enumerate(ENDPOINTS.values()):
        data = [r for r in rows if r['outcome_label']==title]
        observed = sorted(r['mde_absolute'] for r in data if r['testability']==TESTABLE)
        absent = sorted(r['gene'] for r in data if r['frozen_harmonization_status']=='outcome_position_missing')
        ambiguous = sorted(r['gene'] for r in data if r['frozen_harmonization_status']=='palindrome_frequency_ambiguous')
        no_iv = sorted(r['gene'] for r in data if r['testability']==NO_IV)
        assert len(observed)+len(absent)+len(ambiguous)+len(no_iv)==117
        assert all(v>0 for v in observed)
        axis = fig.add_subplot(gs[0,col])
        axis.set_title(title,loc='left',fontweight='bold',pad=8,color=ink)
        axis.scatter(range(1,len(observed)+1),observed,s=6,color=teal,linewidths=0,zorder=3)
        axis.set_xlim(0,117)
        axis.set_yscale('log')
        axis.set_ylim(.009,.62)
        axis.yaxis.set_major_locator(FixedLocator([.01,.02,.05,.10,.20,.50]))
        axis.yaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{v:g}'))
        axis.grid(axis='y',color='#e3eaec',linewidth=.7)
        axis.set_xlabel(f'Testable protein rank (n = {len(observed)})',color=ink)
        axis.set_ylabel(f'MDE ({scale})',color=ink)
        axis.spines[['left','bottom']].set_color(gray)
        axis.tick_params(color=gray,labelcolor=ink)
        summary = fig.add_subplot(gs[1,col])
        summary.axis('off')
        summary.text(0,.95,f'Not testable  |  {117-len(observed)} of 117',fontsize=10.5,fontweight='bold',color=rust,transform=summary.transAxes)
        for y,label,genes in [(0.73,'Missing outcome variant',absent),(.245,'Unresolved palindromic allele',ambiguous),(-.035,'No eligible instrument',no_iv)]:
            summary.text(0,y,f'{label} ({len(genes)})',fontweight='bold',color=ink,transform=summary.transAxes,va='top',fontsize=7.8)
            if genes:
                lines = ['  '.join(genes[i:i+6]) for i in range(0,len(genes),6)]
                summary.text(0,y-.12,'\n'.join(lines),fontsize=7.2,linespacing=1.2,color=gray,transform=summary.transAxes,va='top')
    fig.savefig(OUT/'mde_detectability.pdf')
    fig.savefig(OUT/'mde_detectability.svg')
    fig.savefig(OUT/'mde_detectability.png',dpi=600)
    plt.close(fig)


if __name__=='__main__':
    data = get_rows()
    with (OUT/'mde_frozen117.csv').open('w',newline='') as dest:
        writer=csv.DictWriter(dest,list(data[0])); writer.writeheader(); writer.writerows(data)
    plot(data)
    from statistics import median
    for ep, (label, _) in ENDPOINTS.items():
        rows = [r for r in data if r['outcome_label']==label]
        values = [x['mde_absolute'] for x in rows if x['mde_absolute']]
        print(label,dict(Counter(r['frozen_harmonization_status'] for r in rows)),min(values),median(values),max(values))
