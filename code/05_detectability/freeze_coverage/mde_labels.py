"""Export the frozen detectability results with verified outcome units."""
import csv
import math
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter

OUT = Path('outputs')
sys.path.insert(0, str(Path('work/freeze_supplement').resolve()))
from mde import get_rows, TESTABLE, NO_IV

SCALES = {'LV mass': 'SD of covariate-adjusted inverse-normal LV mass', 'HERMES2 HF': 'HF log-odds'}
TICKS = [.01, .02, .05, .10, .20, .50]
KEY_OFFSETS = {
    'LV mass': {'MST1': (12,-10), 'HP':(-9,18), 'APOH':(3,-16), 'TF':(-17,17),
                'FGF21':(16,-12), 'HAMP':(-16,17), 'CP':(10,14)},
    'HERMES2 HF': {'MST1':(16,1), 'HP':(-5,16), 'APOH':(6,-16), 'TF':(-10,16),
                   'FGF21':(13,-13)},
}
KEY_GENES = set(KEY_OFFSETS['LV mass'])


def units(row):
    lv = row['outcome_label']=='LV mass'
    mde = row['mde_absolute']
    return dict(row, outcome_scale=SCALES[row['outcome_label']],
                exposure_scale='per 1 SD of inverse-normalized protein abundance',
                lv_mass_mde_sd=mde if lv else '', hf_mde_log_odds=mde if not lv else '',
                hf_mde_or_decrease=math.exp(-mde) if mde and not lv else '')


def draw(rows):
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                         'font.size':8.5,'pdf.fonttype':42,'svg.fonttype':'none',
                         'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.7})
    ink, teal, rust, gray = '#1a2832','#1f7581','#a15b37','#586670'
    fig = plt.figure(figsize=(7.2,5.35),facecolor='white')
    gs = fig.add_gridspec(2,2,left=.09,right=.885,top=.825,bottom=.14,hspace=.46,wspace=.33,height_ratios=[2.25,1.0])
    fig.text(.09,.95,'Detectability in the frozen 117-protein panel',fontsize=15,fontweight='bold',color=ink)
    fig.text(.09,.904,'Minimum detectable absolute effect  |  two-sided α = 0.05  |  80% power',color=gray,fontsize=9)
    for col,title in enumerate(SCALES):
        data = [r for r in rows if r['outcome_label']==title]
        ranked=sorted((r for r in data if r['testability']==TESTABLE),key=lambda r:(r['mde_absolute'],r['gene']))
        vals=[r['mde_absolute'] for r in ranked]
        assert all(v>0 for v in vals)
        axis = fig.add_subplot(gs[0,col])
        axis.set_title(title,loc='left',fontweight='bold',pad=8,color=ink)
        axis.scatter(range(1,len(vals)+1),vals,s=6,color=teal,linewidths=0,zorder=3)
        axis.set_xlim(0,117)
        axis.set_yscale('log')
        axis.set_ylim(.009,.62)
        axis.yaxis.set_major_locator(FixedLocator(TICKS))
        axis.yaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{v:g}'))
        axis.grid(axis='y',color='#e3eaec',linewidth=.7)
        axis.set_xlabel(f'Testable protein rank (n = {len(vals)})',color=ink)
        axis.set_ylabel('MDE (SD)' if col==0 else 'MDE (log-odds)',color=ink)
        axis.spines[['left','bottom']].set_color(gray)
        for rank,r in enumerate(ranked,1):
            g=r['gene']
            if g not in KEY_GENES:
                continue
            offset=KEY_OFFSETS[title][g]
            axis.scatter(rank,r['mde_absolute'],s=20,color=rust,edgecolors='white',linewidths=.55,zorder=5)
            axis.annotate(g,xy=(rank,r['mde_absolute']),xytext=offset,textcoords='offset points',
                          ha='center',va='center',fontsize=8,fontweight='bold',color=ink,
                          arrowprops={'arrowstyle':'-','color':gray,'lw':.55,'shrinkA':2,'shrinkB':2},zorder=6)
        axis.tick_params(color=gray,labelcolor=ink)
        if col==1:
            secondary = axis.twinx()
            secondary.set_yscale('log')
            secondary.set_ylim(axis.get_ylim())
            secondary.yaxis.set_major_locator(FixedLocator(TICKS))
            secondary.yaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{math.exp(v):.3f}'))
            secondary.minorticks_off()
            secondary.spines[['left','bottom']].set_visible(False)
            secondary.spines['right'].set_visible(True)
            secondary.spines['right'].set_color(gray)
            secondary.tick_params(axis='y',color=gray,labelcolor=ink,labelsize=7.4)
            secondary.set_ylabel('Detectable OR (increase)',fontsize=8.2,color=ink)
        summary = fig.add_subplot(gs[1,col]); summary.axis('off')
        summary.text(0,.95,f'Not testable  |  {117-len(vals)} of 117',fontsize=10.5,fontweight='bold',color=rust,transform=summary.transAxes)
        absent = sorted(r['gene'] for r in data if r['frozen_harmonization_status']=='outcome_position_missing')
        uncertain = sorted(r['gene'] for r in data if r['frozen_harmonization_status']=='palindrome_frequency_ambiguous')
        no_iv = sorted(r['gene'] for r in data if r['testability']==NO_IV)
        assert len(vals)+len(absent)+len(uncertain)+len(no_iv)==117
        for y,label,genes in [(.71,'Missing outcome variant',absent),(.23,'Unresolved palindromic allele',uncertain),(-.05,'No eligible instrument',no_iv)]:
            summary.text(0,y,f'{label} ({len(genes)})',fontweight='bold',color=ink,transform=summary.transAxes,va='top',fontsize=7.8)
            if genes:
                lines=['  '.join(genes[i:i+6]) for i in range(0,len(genes),6)]
                summary.text(0,y-.12,'\n'.join(lines),fontsize=7,linespacing=1.17,color=gray,transform=summary.transAxes,va='top')
        if col==1:
            keys_missing=sorted(KEY_GENES & set(absent+uncertain+no_iv))
            assert keys_missing==['CP','HAMP']
            summary.text(0,-.22,'Key proteins not testable  |  '+', '.join(keys_missing),fontsize=7.3,
                         fontweight='bold',color=rust,transform=summary.transAxes,va='top')
    fig.text(.09,.06,'Per 1 SD of inverse-normalized protein abundance. LV mass uses SD of the adjusted, normalized trait.',fontsize=7.2,color=gray)
    fig.text(.09,.043,'HF OR = exp(log-odds MDE).',fontsize=7.2,color=gray)
    fig.text(.09,.021,'Not testable does not mean a negative result.',fontsize=8.2,fontweight='bold',color=ink)
    fig.savefig(OUT/'mde_detectability_keylabels.pdf')
    fig.savefig(OUT/'mde_detectability_keylabels.svg')
    fig.savefig(OUT/'mde_detectability_keylabels.png',dpi=600)
    plt.close(fig)


if __name__=='__main__':
    rows=[units(row) for row in get_rows()]
    with (OUT/'mde_frozen117_keylabels.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0])); w.writeheader(); w.writerows(rows)
    draw(rows)
