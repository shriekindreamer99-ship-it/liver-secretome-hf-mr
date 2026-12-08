import os
"""Equal-coordinate plot of the locked primary comparison and both 95% intervals."""
from collections import Counter
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, FuncFormatter

PROJECT = Path(__file__).resolve().parents[2]
OUT = PROJECT/'outputs/observational_comparison'
INK = '#1B303C'
MUTED = '#526775'
NEUTRAL = '#9DA9B0'
NO_ASSOC = 'observation_threshold_unmet'
STYLES = {
    NO_ASSOC: (NEUTRAL,'o',.32),
    'A': ('#B96848','o',.73),
    'B': ('#225F80','D',.87),
    'C': ('#007F78','^',.87),
}
OFFSETS = {'APOH':(-40,-31),'MST1':(18,48),'APOA2':(24,-1)}
X = ['fixed_log_hr','fixed_log_ci_low','fixed_log_ci_high']
Y = ['genetic_log_or','genetic_log_ci_low','genetic_log_ci_high']


def configure():
    for variant in ('Arial.ttf','Arial Bold.ttf'):
        f=Path(os.environ.get('LIVER_MR_FONT_DIR', 'licensed-times-new-roman'))/variant
        if f.exists():
            font_manager.fontManager.addfont(str(f))
    mpl.rcParams.update({
        'font.family':['Arial','Helvetica','DejaVu Sans'],
        'pdf.fonttype':42,'svg.fonttype':'none','font.size':8,
        'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':INK,
        'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,
        'xtick.color':MUTED,'ytick.color':MUTED,'xtick.labelsize':7.6,'ytick.labelsize':7.6,
        'xtick.major.width':.62,'ytick.major.width':.62,'xtick.major.size':2.6,'ytick.major.size':2.6,
    })


def main():
    configure()
    with (OUT/'figure_source_data.csv').open(newline='') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==89
    values={r['gene']:[float(r[k]) for k in X+Y] for r in rows}
    categories=Counter(r['fixed_category'] for r in rows)
    assert set(categories)<=set(STYLES)
    lo,hi=-.48,.36
    assert all(lo < value < hi for row in values.values() for value in row)
    fig=plt.figure(figsize=(7.086614,5.314961))
    ax=fig.add_axes([.103,.138,104/180,104/135])
    ax.set(xlim=(lo,hi),ylim=(lo,hi))
    ax.set_aspect('equal',adjustable='box')
    ax.xaxis.set_major_locator(MultipleLocator(.2))
    ax.yaxis.set_major_locator(MultipleLocator(.2))
    fmt=FuncFormatter(lambda x,_: '0' if abs(x)<1e-10 else f'{x:.1f}'.replace('-', '−'))
    ax.xaxis.set_major_formatter(fmt)
    ax.yaxis.set_major_formatter(fmt)
    ax.axhline(0,color='#AFBAC2',lw=.68,zorder=0)
    ax.axvline(0,color='#AFBAC2',lw=.68,zorder=0)
    ax.plot([lo,hi],[lo,hi],ls=(0,(4,3)),color='#718495',lw=.8,zorder=0)
    ax.set_xlabel('Observational log HR for incident HF',labelpad=5)
    ax.set_ylabel('Genetic log OR for HF',labelpad=5)
    fig.text(.103,.968,'Observational and genetic associations with heart failure',size=11.2,weight='bold',va='top')
    fig.text(.103,.931,'89 protein pairs  ·  Fixed-effect observational meta-analysis',size=8.4,color=MUTED,va='top')

    for category,(color,mark,alpha) in STYLES.items():
        block=[r for r in rows if r['fixed_category']==category]
        coords=[values[r['gene']] for r in block]
        if not coords:
            continue
        for a,l,u,b,gl,gu in coords:
            assert l<=a<=u and gl<=b<=gu
        ax.hlines([v[3] for v in coords],[v[1] for v in coords],[v[2] for v in coords],
                  color=color,alpha=alpha,lw=.67,zorder=1 if category==NO_ASSOC else 2)
        ax.vlines([v[0] for v in coords],[v[4] for v in coords],[v[5] for v in coords],
                  color=color,alpha=alpha,lw=.67,zorder=1 if category==NO_ASSOC else 2)
        ax.scatter([v[0] for v in coords],[v[3] for v in coords],color=color,
                   marker=mark,s=12 if category==NO_ASSOC else 20,alpha=alpha if category==NO_ASSOC else .97,
                   edgecolor='white' if category!=NO_ASSOC else 'none',linewidth=.43,
                   zorder=2.5 if category==NO_ASSOC else 3)

    labels=[r for r in rows if r['gene'] in ('APOH','MST1') or r['fixed_a_prime']=='True']
    label_artists=[]
    for r in labels:
        g=r['gene']
        x,_,_,y,_,_=values[g]
        color=STYLES[r['fixed_category']][0]
        ax.scatter([x],[y],s=20,c=[color],edgecolors=INK,linewidth=.60,zorder=5)
        dx,dy=OFFSETS.get(g,(19,-14))
        a=ax.annotate(g,(x,y),xytext=(dx,dy),textcoords='offset points',fontsize=7.9,
                      weight='bold',ha='left' if dx>0 else 'right',va='center',color=INK,
                      arrowprops={'arrowstyle':'-', 'color':'#5B717F', 'lw':.65,'shrinkA':2.2,'shrinkB':3.4},
                      zorder=6)
        label_artists.append(a)

    entries=[
        ('A  Magnitude incompatible',f"{categories['A']} proteins"),
        ('B  Uncertain',f"{categories['B']} proteins"),
        ('C  Compatible',f"{categories['C']} proteins"),
        ('Observational threshold unmet',f"{categories[NO_ASSOC]} proteins"),
    ]
    lx=.722
    fig.text(lx,.835,'Descriptive classification',fontsize=8.7,weight='bold')
    for j,((title,count),(color,mark,alpha)) in enumerate(zip(entries,[STYLES[s] for s in ['A','B','C',NO_ASSOC]])):
        y=.783-j*.092
        fig.add_artist(Line2D([lx+.010],[y],marker=mark,ms=4,color=color,alpha=alpha if j==3 else 1,
                              linestyle='none',transform=fig.transFigure))
        fig.text(lx+.031,y,title,va='center',fontsize=7.6)
        fig.text(lx+.031,y-.028,count,va='center',fontsize=7.2,color=MUTED)
    fig.add_artist(Line2D([lx,lx+.027],[.397,.397],color='#718495',ls=(0,(4,3)),lw=.75,transform=fig.transFigure))
    fig.text(lx+.034,.397,'Equal log estimates',va='center',fontsize=7.6)
    fig.add_artist(Line2D([lx,lx+.027],[.345,.345],color='#AFBAC2',lw=.75,transform=fig.transFigure))
    fig.text(lx+.034,.345,'HR or OR = 1',va='center',fontsize=7.6)
    fig.text(lx,.283,'Bars indicate 95% CIs',fontsize=7.5,color=MUTED)

    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    bounds=ax.get_window_extent(renderer)
    for a in label_artists:
        # Use the annotation's text-only box rather than its leader line.
        import matplotlib.text as mtext
        box=mtext.Text.get_window_extent(a,renderer)
        assert bounds.contains(box.x0,box.y0) and bounds.contains(box.x1,box.y1),a.get_text()
    fig.savefig(OUT/'observational_genetic_comparison.pdf',facecolor='white')
    fig.savefig(OUT/'observational_genetic_comparison.svg',facecolor='white')
    fig.savefig(OUT/'observational_genetic_comparison.png',dpi=600,facecolor='white')
    fig.savefig(OUT/'observational_genetic_comparison.tiff',dpi=600,facecolor='white',
                pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(WORK_PREVIEW,dpi=300,facecolor='white')
    plt.close(fig)


WORK_PREVIEW=Path(__file__).resolve().parent/'figure_preview.png'
if __name__=='__main__':
    main()
