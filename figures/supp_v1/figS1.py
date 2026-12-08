"""Fig. S1 | Genetically predicted liver fat and LV mass, three MR estimators."""
import pandas as pd
from figlib import *

d = pd.read_csv(DATA / "FigS1_liver_fat_gate.csv")
meth = [("IVW", "IVW (prespecified criterion)"), ("Weighted_median", "Weighted median"), ("MR_Egger", "MR-Egger")]
panels = [("a", "haas", "MRI liver fat", "per SD of inverse-normal-transformed MRI liver fat", (-0.30, 0.15),
           [-0.3, -0.2, -0.1, 0, 0.1]),
          ("b", "nafld", "FinnGen R13 NAFLD", "per unit increase in log odds of NAFLD", (-0.18, 0.06),
           [-0.15, -0.1, -0.05, 0, 0.05])]
RH = 0.24
sc = Scene(height=3.05)
XL, XF, WF, XT, XP = 0.25, 1.75, 2.6, 4.6, 7.0
for k, (L, ex, name, unit, xlim, xt) in enumerate(panels):
    y0 = 0.05 + k * 1.52
    sc.letter(0, y0, L)
    kk = int(d[d.exposure == ex].k.iloc[0])
    sc.text(XL, y0 + 0.09, f"{name} (k = {kk})", size=LABEL, bold=True, w=1.6)
    sc.text(XT, y0 + 0.09, "β (95% CI)", size=TICK, bold=True, w=1.5)
    sc.text(XP, y0 + 0.09, "P", size=TICK, bold=True, align="right", w=0.5, x2=None) if False else \
        sc.text(XP - 0.5, y0 + 0.09, "P", size=TICK, bold=True, align="right", w=0.5)
    top = y0 + 0.28
    ax = Ax(sc, XF, top, WF, RH * 3, xlim, (0, 3))
    ax.vline(0, stroke=MID, lw=0.5, dash="dash")
    for i, (mk, ml) in enumerate(meth):
        r = d[(d.exposure == ex) & (d.method == mk)].iloc[0]
        yc = top + (i + 0.5) * RH
        sc.text(XL + 0.1, yc, ml, size=TICK, w=1.6)
        col = BLUE if mk == "IVW" else INK
        sc.line(ax.fx(max(r.ci_low, xlim[0])), yc, ax.fx(min(r.ci_high, xlim[1])), yc, stroke=col, lw=0.9)
        sc.marker(ax.fx(r.beta), yc, "s", s=0.075, fill=col)
        sc.text(XT, yc, minus(f"{r.beta:.3f} ({r.ci_low:.3f} to {r.ci_high:.3f})"), size=TICK, w=1.6)
        ptxt = f"{r.p:.3f}" if r.p >= 0.001 else f"{r.p:.1e}"
        sc.text(XP - 0.5, yc, ptxt, size=TICK, align="right", w=0.5)
    ax.spines(left=False)
    ax.xticks(xt)
    ax.xlabel(f"LV mass (SD) {unit}", dy=0.2, size=TICK)
sc.save(HERE / "build/figS1.json")
