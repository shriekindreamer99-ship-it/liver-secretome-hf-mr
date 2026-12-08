"""Fig. S2 | Prespecified anchor proteins: genetic estimates for LV mass and HERMES2 HF."""
import math
import pandas as pd
from figlib import *

d = pd.read_csv(DATA / "FigS2_anchors.csv")
RH = 0.26
n = len(d)
sc = Scene(height=0.42 + n * RH + 0.72)
top = 0.42
XL = 0.15
lab = {"SELENOP": "SELENOP", "TF": "TF", "CP": "CP", "HAMP": "HAMP", "HP": "HP",
       "HP_excl": "HP, excluding rs217184", "FGF21": "FGF21", "HPX": "HPX"}
plat = {"deCODE": "deCODE", "UKB_PPP": "UKB-PPP"}
sc.text(XL, top - 0.15, "Anchor protein", size=TICK, bold=True, w=1.5)
sc.text(1.55, top - 0.15, "Platform", size=TICK, bold=True, w=0.7)
axes = [("a", Ax(sc, 2.45, top, 2.0, n * RH, (-0.2, 0.25), (0, n)), "LV mass (SD per SD of protein)",
         [-0.2, -0.1, 0, 0.1, 0.2], None),
        ("b", Ax(sc, 4.95, top, 2.0, n * RH, (math.log(0.85), math.log(1.35)), (0, n)), "HERMES2 HF (RR per SD of protein)",
         [math.log(v) for v in (0.9, 1.0, 1.1, 1.2, 1.3)], ["0.9", "1.0", "1.1", "1.2", "1.3"])]
for L, ax, xl, xt, xtl in axes:
    sc.letter(ax.x0 - 0.3, 0.02, L)
    sc.text(ax.x0 - 0.12, 0.1, "LV mass" if L == "a" else "HERMES2 HF", size=LABEL, bold=True, w=1.5)
    ax.vline(0, stroke=MID, lw=0.5, dash="dash")
for i, r in d.iterrows():
    yc = top + (i + 0.5) * RH
    if i % 2 == 0:
        sc.rect(XL - 0.05, yc - RH / 2, 6.9, RH, fill=FAINT)
    excl = r.row == "HP_excl"
    sc.text(XL + (0.12 if excl else 0), yc, lab[r.row], size=TICK, w=1.5, italic=False, color=INK)
    sc.text(1.55, yc, plat.get(r.platform, "—") if isinstance(r.platform, str) else "—", size=TICK, w=0.8)
    for k, (L, ax, xl, xt, xtl) in enumerate(axes):
        if k == 0:
            b, lo, hi, ok = r.lv_beta, r.lv_lo, r.lv_hi, not pd.isna(r.lv_beta)
        else:
            b, lo, hi, ok = r.hf_logrr, r.hf_lo, r.hf_hi, not pd.isna(r.hf_logrr)
        if not ok:
            msg = "No eligible instrument" if r.row == "HPX" else "Lead variant absent"
            sc.text(ax.x0 + ax.w / 2, yc, msg, size=NOTE, color=MID, align="center", w=ax.w, italic=True)
            continue
        col = DARK if excl else BLUE
        sc.line(ax.fx(max(lo, ax.xlim[0])), yc, ax.fx(min(hi, ax.xlim[1])), yc, stroke=col, lw=0.9)
        if excl:
            for xe in (lo, hi):
                sc.line(ax.fx(xe), yc - 0.045, ax.fx(xe), yc + 0.045, stroke=col, lw=0.9)
        sc.marker(ax.fx(b), yc, "d" if excl else "s", s=0.045 if excl else 0.075, fill="FFFFFF" if excl else col, stroke=col if excl else None, lw=0.6)
for L, ax, xl, xt, xtl in axes:
    ax.spines(left=False)
    ax.xticks(xt, xtl)
    ax.xlabel(xl, dy=0.2, size=TICK)
ly = top + n * RH + 0.55
sc.legend(XL, ly, [("Stage 1 lead variant (Wald ratio)", dict(kind="s", fill=BLUE, s=0.075)),
                   ("HP r² < 0.1 instruments excluding the lead (generalized IVW)", dict(kind="d", fill="FFFFFF", stroke=DARK, s=0.07))],
          size=NOTE, gap=0.35)
sc.save(HERE / "build/figS2.json")
