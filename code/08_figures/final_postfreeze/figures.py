import csv
from collections import Counter
from pathlib import Path

import matplotlib as mpl

mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter

DEST = Path('outputs/final_postfreeze')
INK, MUTED, GRID = '#202e36', '#4c5f6d', '#d3dde1'
TEAL, RUST = '#216d78', '#a44e37'
PP_COLORS = ('#eef2f4', '#adc0cb', '#71889b', RUST, TEAL)
CLASS_NAMES = {'共享':'Shared', '不同变异':'Distinct', '信号弱':'Weak signal', '后验分散':'Diffuse'}
COMP = {'lv_mass':'LV', 'hermes':'HER', 'finngen':'FG'}
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                     'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none','text.color':INK,
                     'axes.labelcolor':INK,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.linewidth':.7,'xtick.color':INK,'ytick.color':INK,'legend.frameon':False})


def read(name):
    with (DEST/name).open(newline='') as f:
        return list(csv.DictReader(f))


def save(fig,stem,destination=DEST):
    fig.savefig(destination/f'{stem}.pdf',facecolor='white')
    fig.savefig(destination/f'{stem}.svg',facecolor='white')
    fig.savefig(destination/f'{stem}.png',dpi=600,facecolor='white')
    plt.close(fig)


def mde_plot():
    rows=read('a1_mde_cumulative.csv')
    fig, ax=plt.subplots(1,2,figsize=(7.1,3.6),sharey=True)
    fig.subplots_adjust(left=.12,right=.97,top=.76,bottom=.27,wspace=.22)
    fig.text(.12,.94,'Minimum detectable effects in the frozen protein panel',fontsize=13,weight='bold')
    fig.text(.12,.873,'Two-sided α = 0.05  |  80% power  |  Per 1 SD higher inverse-normalized protein abundance',fontsize=7.7,color=MUTED)
    labels=('LV mass MDE (phenotype SD)','HF MDE (increase in odds)')
    for j,(axis,outcome) in enumerate(zip(ax,('LV mass','HERMES2 HF'))):
        subset=[r for r in rows if r['outcome']==outcome]
        numeric=[float(r['plot_value']) for r in subset]
        y=[float(r['cdf_all'])*100 for r in subset]
        x0=.002
        x1=max(numeric)*1.25
        axis.step([x0,*numeric,x1],[0,*y,y[-1]],where='post',lw=2,color=TEAL)
        for mark in (.05,.10,.20):
            axis.axvline(mark,lw=.65,ls='--',color='#a6b6bd',zorder=0)
        axis.axhline(100,lw=.6,color=GRID,zorder=0)
        axis.scatter([numeric[-1]],[y[-1]],s=13,zorder=4,color=TEAL)
        axis.set(xscale='log',xlim=(x0,x1),ylim=(0,105),xlabel=labels[j])
        axis.set_title(outcome,loc='left',fontsize=10,weight='bold',pad=7)
        ticks=[t for t in (.005,.02,.05,.10,.20,.50,1,2) if t<x1*.99]
        axis.set_xticks(ticks,[f'{t:.3g}' if not j else f'{t*100:g}%' for t in ticks],fontsize=7)
        axis.minorticks_off()
        axis.text(.04,.93,f'{len(subset)}/117 testable',transform=axis.transAxes,va='top',color=MUTED)
        axis.text(.04,.81,f'{117-len(subset)} untestable',transform=axis.transAxes,va='top',color=MUTED)
    ax[0].set_ylabel('Cumulative share of 117 proteins')
    ax[0].yaxis.set_major_formatter(PercentFormatter(xmax=100,decimals=0))
    fig.text(.12,.10,'Post-freeze supplement. Dashed lines mark the three scenarios. The gap to 100% is untestable.',fontsize=7.4,color=MUTED)
    fig.text(.12,.055,'Coverage or allele alignment can make a protein untestable. HF uses exp(MDE) − 1.',fontsize=7.4,color=MUTED)
    save(fig,'a1_mde_cumulative')


def coloc_plot(destination=DEST, rename_weak=False):
    rows=read('a2_coloc_classes_54.csv')
    names=dict(CLASS_NAMES)
    if rename_weak:
        names['信号弱']='Protein-side only*'
    order={c:i for i,c in enumerate(names)}
    rows.sort(key=lambda r:(order[r['grouping']],r['gene'],r['platform'],r['outcome']))
    totals=Counter(r['grouping'] for r in rows)
    fig,axes=plt.subplots(1,2,figsize=(8.1,8.7))
    fig.subplots_adjust(left=.225,right=.86 if rename_weak else .906,top=.827,bottom=.145 if rename_weak else .122,wspace=1.15 if rename_weak else .85)
    fig.text(.085,.963,'Colocalization posteriors across 54 frozen comparisons',fontsize=13,weight='bold')
    count_label='     '.join(f'{label} {totals[c]}' for c,label in names.items())
    fig.text(.085,.926,'Post-freeze supplement   |   '+count_label,fontsize=8,color=MUTED)
    groups=['H0  Neither', 'H1  Protein only', 'H2  Outcome only', 'H3  Distinct', 'H4  Shared']
    fig.legend(handles=[Patch(facecolor=c,edgecolor='none',label=g) for c,g in zip(PP_COLORS,groups)],
               loc='upper left',bbox_to_anchor=(.075,.893),ncol=5,fontsize=7.5,columnspacing=1.35)
    for ax, subset in zip(axes,(rows[:27],rows[27:])):
        labels=[]
        for i,row in enumerate(subset):
            gene,platform,outcome=row['gene'],row['platform'],row['outcome']
            exception=rename_weak and row['grouping']=='信号弱' and row['top_single_hypothesis']!='H1'
            labels.append(f'{gene}  {"D" if platform=="deCODE" else "U"} · {COMP[outcome]}' + (' †' if exception else ''))
            left=0
            for h,color in enumerate(PP_COLORS):
                width=float(row[f'PP.H{h}'])
                ax.barh(i,width,left=left,height=.69,color=color,linewidth=0)
                left+=width
            if i==0 or row['grouping']!=subset[i-1]['grouping']:
                if i:
                    ax.axhline(i-.5,color=GRID,lw=.7)
                ax.text(1.04,i,names[row['grouping']],va='center',ha='left',fontsize=7,color=MUTED,
                        transform=ax.get_yaxis_transform(),clip_on=False)
        ax.set(ylim=(len(subset)-.45,-.55),xlim=(0,1),xlabel='Posterior probability')
        ax.set_xticks([0,.25,.5,.75,1])
        ax.set_yticks(range(len(labels)),labels,fontsize=7)
        ax.tick_params(axis='y',length=0,pad=5)
        ax.spines['left'].set_visible(False)
    fig.text(.085,.074 if rename_weak else .056,'D = deCODE; U = UKB-PPP. LV = LV mass; HER = HERMES2 HF; FG = FinnGen R12 HF.',fontsize=7.4,color=MUTED)
    if rename_weak:
        fig.text(.085,.050,'Shared: H4 > 0.8. Distinct: H3 > 0.8. * Group rule: H0 + H1 + H2 > 0.8. All others: diffuse.',fontsize=7.4,color=MUTED)
        fig.text(.085,.026,'† H0 dominates in three APOA2/deCODE comparisons. The other 13 group rows have H1 > 0.8.',fontsize=7.4,color=MUTED)
    else:
        fig.text(.085,.030,'Shared: H4 > 0.8. Distinct: H3 > 0.8. Weak signal: H0 + H1 + H2 > 0.8. All others: diffuse.',fontsize=7.4,color=MUTED)
    save(fig,'a2_coloc_stacked_54',destination)


if __name__=='__main__':
    mde_plot()
    coloc_plot()
