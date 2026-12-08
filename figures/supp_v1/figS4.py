"""Fig. S4 | External observational check: Shah HR, CHS+AGES-RS HR and HERMES2 RR for matched proteins."""
import math
import os
import pandas as pd
from figlib import *

source = HERE.parents[1] / "results/recheck/external_check/Fig_S4_source_data.csv"
source = Path(os.environ.get("LIVER_MR_EXTERNAL_FIGURE_DATA", source))
if not source.is_file():
    raise SystemExit("Run code/06_observational/external_check/analyze_external.py with your local Njoroge workbook first.")
d = pd.read_csv(source)
m = d[d.njoroge_s9_matched == True].copy()
m["up"] = m.shah_hr > 1
m = pd.concat([m[m.up].sort_values("shah_hr", ascending=False), m[~m.up].sort_values("shah_hr")])
A_COL, A2_COL, B_COL = TERRA, "F2C7A6", BLUE_L
RH = 0.29
n = len(m)
top = 0.42
sc = Scene(height=top + n * RH + 0.95)
XL = 0.05
ax = Ax(sc, 1.25, top, 3.9, n * RH, (math.log(0.62), math.log(1.45)), (0, n))
ax.vline(0, stroke=MID, lw=0.5, dash="dash")
sc.text(XL, top - 0.16, "Protein", size=TICK, bold=True, w=1.0)
cx = {"orig": 5.45, "ext": 6.1, "strict": 6.72}
sc.text(cx["orig"], top - 0.2, "Original\nclass", size=TICK, bold=True, align="center", w=0.7, h=0.26)
sc.text(cx["ext"], top - 0.2, "External\nclass", size=TICK, bold=True, align="center", w=0.7, h=0.26)
sc.text(cx["strict"], top - 0.2, "External\nstrict", size=TICK, bold=True, align="center", w=0.7, h=0.26)
L = lambda v: math.log(max(min(v, 1.45), 0.62))
def cls_col(c):
    return A_COL if c in ("A", "A′") else B_COL
for i, (_, r) in enumerate(m.iterrows()):
    yc = top + (i + 0.5) * RH
    if i % 2 == 0:
        sc.rect(XL - 0.03, yc - RH / 2, 7.0, RH, fill=FAINT)
    sc.text(XL, yc, r.protein, size=TICK, w=1.0)
    for dy, lo, hi, est, kind in [(-0.085, r.shah_ci_low, r.shah_ci_high, r.shah_hr, "shah"),
                                  (0.0, r.njoroge_s9_ci_low, r.njoroge_s9_ci_high, r.njoroge_s9_hr, "ext"),
                                  (0.085, r.hermes2_ci_low, r.hermes2_ci_high, r.hermes2_rr, "gen")]:
        y = yc + dy
        if kind == "shah":
            sc.line(ax.fx(L(lo)), y, ax.fx(L(hi)), y, stroke=MID, lw=0.7)
            sc.marker(ax.fx(L(est)), y, "s", s=0.05, fill="FFFFFF", stroke=DARK, lw=0.6)
        elif kind == "ext":
            sc.line(ax.fx(L(lo)), y, ax.fx(L(hi)), y, stroke=DARK, lw=0.8)
            sc.marker(ax.fx(L(est)), y, "s", s=0.055, fill=DARK)
        else:
            col = cls_col(r.external_class)
            sc.line(ax.fx(L(lo)), y, ax.fx(L(hi)), y, stroke=col if col != B_COL else BLUE, lw=0.9)
            sc.marker(ax.fx(L(est)), y, "o", s=0.06, fill=col, stroke=BLUE if col == B_COL else None, lw=0.6)
    sc.text(cx["orig"], yc, r.original_class, size=TICK, align="center", w=0.7)
    sc.text(cx["ext"], yc, r.external_class, size=TICK, align="center", w=0.7,
            bold=(r.external_class != r.original_class))
    sc.text(cx["strict"], yc, "Yes" if r.strict_a else "No", size=TICK, align="center", w=0.7,
            color=INK if r.strict_a else MID)
ax.spines(left=False)
ticks = [0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4]
ax.xticks([math.log(v) for v in ticks], [f"{v:.1f}" for v in ticks])
ax.xlabel("HR or RR per SD of protein (log scale)", dy=0.2, size=TICK)
ly = top + n * RH + 0.55
sc.legend(XL, ly, [("Original observational HR (ARIC + HUNT)", dict(kind="s", fill="FFFFFF", stroke=DARK, s=0.06)),
                   ("External observational HR (CHS + AGES-RS)", dict(kind="s", fill=DARK, s=0.06))], size=NOTE, gap=0.3)
sc.legend(XL, ly + 0.19, [("Genetic RR (HERMES2), class A", dict(kind="o", fill=A_COL, s=0.065)),
                          ("Genetic RR, class B", dict(kind="o", fill=B_COL, stroke=BLUE, s=0.065))], size=NOTE, gap=0.3)
sc.save(HERE / "build/figS4.json")
