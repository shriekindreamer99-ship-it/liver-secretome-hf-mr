"""New Fig. 3 | Observational–genetic compatibility for liver-enriched proteins and incident HF.
Observational: Shah et al. 2024 fixed-effect meta-analysis (HR per SD).
Genetic: frozen lead cis-pQTL Wald estimates on HERMES2 all-cause HF (reported by HERMES2 as relative risk).
Classification read from the locked-rule output (supplement_protein_comparison.csv); nothing reclassified here."""
import math
import pandas as pd
from figlib import *

d = pd.read_csv(DATA / "Fig3/data/supplement_protein_comparison.csv")
p = d[d.pairable == True].copy()
assoc = p[p.fixed_associated == True].copy()
assert len(p) == 89 and len(assoc) == 25

A_COL, A2_COL, B_COL = TERRA, "F2C7A6", BLUE_L
GREY_PT = "BFC6CC"


def cls_color(r):
    return A_COL if r.fixed_category == "A" else B_COL


sc = Scene(height=5.95)

# ---------------- a  overview scatter -------------------------------------------
sc.letter(0, 0.02, "a", "Observational HR vs. genetic estimate (89 proteins)")
ax = Ax(sc, 0.55, 0.42, 2.75, 2.45, (0.8, 1.4), (0.62, 1.3), xlog=True, ylog=True)
for v in [0.9, 1.1, 1.25]:
    ax.vline(v, stroke=FAINT, lw=0.4)
for v in [0.7, 0.8, 0.9, 1.1, 1.2]:
    ax.hline(v, stroke=FAINT, lw=0.4)
ax.vline(1, stroke=MID, lw=0.5)
ax.hline(1, stroke=MID, lw=0.5)
lo_, hi_ = 0.8, 1.3
sc.line(ax.fx(lo_), ax.fy(lo_), ax.fx(hi_), ax.fy(hi_), stroke=MID, lw=0.6, dash="dash")
sc.text(ax.fx(1.27), ax.fy(1.27) - 0.02, "y = x", size=TICK, align="right", valign="bottom", w=0.5, h=0.12)
# non-associated
for _, r in p[p.fixed_associated != True].iterrows():
    sc.marker(ax.fx(r.fixed_hr), ax.fy(r.genetic_or), "o", s=0.045, fill=GREY_PT)
# associated with both CIs
for _, r in assoc.iterrows():
    col = cls_color(r)
    x, y = ax.fx(r.fixed_hr), ax.fy(r.genetic_or)
    sc.line(ax.fx(r.fixed_ci_low), y, ax.fx(r.fixed_ci_high), y, stroke=col if col != B_COL else BLUE, lw=0.5)
    sc.line(x, ax.fy(r.genetic_ci_low), x, ax.fy(r.genetic_ci_high), stroke=col if col != B_COL else BLUE, lw=0.5)
for _, r in assoc.iterrows():
    col = cls_color(r)
    sc.marker(ax.fx(r.fixed_hr), ax.fy(r.genetic_or), "o", s=0.07, fill=col,
              stroke=INK if r.fixed_a_prime else (BLUE if col == B_COL else "FFFFFF"), lw=0.6)
# labels: prespecified (APOA2 = A', APOH and MST1)
for g, dx, dy, al in [("APOA2", 0.08, 0.0, "left"), ("APOH", -0.08, 0.1, "right"), ("MST1", 0.05, -0.16, "left")]:
    r = p[p.gene == g].iloc[0]
    x, y = ax.fx(r.fixed_hr), ax.fy(r.genetic_or)
    if g != "APOA2":
        sc.marker(x, y, "o", s=0.06, fill=GREY_PT, stroke=INK, lw=0.6)
    sc.line(x, y, x + dx * 0.8, y + dy * 0.8, stroke=INK, lw=0.4)
    sc.text(x + dx, y + dy, g, size=TICK, bold=True, align=al, w=0.6)
ax.spines()
ax.xticks([0.8, 0.9, 1, 1.1, 1.25, 1.4], ["0.8", "0.9", "1", "1.1", "1.25", "1.4"])
ax.yticks([0.7, 0.8, 0.9, 1, 1.1, 1.2], ["0.7", "0.8", "0.9", "1", "1.1", "1.2"])
ax.xlabel("Observational HR for incident HF per SD (Shah et al.)", dy=0.17)
ax.ylabel("Genetic RR for HF per SD (HERMES2)", dx=0.36)
# legend with counts
n = {k: int((assoc.fixed_category == k).sum()) for k in ("A", "B")}
ly = ax.y0 + ax.h + 0.5
sc.legend(0.05, ly, [(f"A Observed magnitude not supported ({n['A']})",
                      dict(kind="o", fill=A_COL, s=0.07))], size=TICK)
sc.items[-1]["w"] = 2.15
sc.legend(2.37, ly, [(f"B Inconclusive ({n['B']})",
                      dict(kind="o", fill=B_COL, stroke=BLUE, s=0.07))], size=TICK)
sc.legend(0.05, ly + 0.19, [("C Compatible in direction and magnitude (0)",
                             dict(kind="o", fill="FFFFFF", stroke=INK, s=0.07))], size=TICK)
sc.legend(0.05, ly + 0.38, [(f"Below observational significance threshold (n = {len(p) - len(assoc)})",
                             dict(kind="o", fill=GREY_PT, s=0.06))], size=TICK)

# ---------------- b  paired estimates for the 25 associated proteins ------------
bx0 = 4.25
sc.letter(3.68, 0.02, "b", "Paired estimates, 25 associated proteins")
assoc = assoc.sort_values("fixed_hr", ascending=False).reset_index(drop=True)
RH = 0.168
bx = Ax(sc, bx0 + 0.32, 0.42, 1.62, RH * len(assoc), (0.6, 1.45), (0, len(assoc)), xlog=True)
bx.vline(1, stroke=MID, lw=0.5)
for i, r in assoc.iterrows():
    yc = bx.y0 + (i + 0.5) * RH
    if i % 2 == 0:
        sc.rect(bx0 - 0.5, yc - RH / 2, 7.06 - (bx0 - 0.5), RH, fill=FAINT)
    # observational: grey open square
    yo, yg = yc - 0.035, yc + 0.035
    sc.line(bx.fx(r.fixed_ci_low), yo, bx.fx(r.fixed_ci_high), yo, stroke=MID, lw=0.7)
    sc.marker(bx.fx(r.fixed_hr), yo, "s", s=0.055, fill="FFFFFF", stroke=DARK, lw=0.6)
    col = cls_color(r)
    sc.line(bx.fx(max(r.genetic_ci_low, 0.6)), yg, bx.fx(r.genetic_ci_high), yg, stroke=col if col != B_COL else BLUE, lw=0.9)
    sc.marker(bx.fx(r.genetic_or), yg, "o", s=0.06, fill=col, stroke=INK if r.fixed_a_prime else None, lw=0.6)
    sc.text(bx.x0 - 0.06, yc, r.gene, size=TICK, align="right", w=0.8)
    tag = ("A′" if r.fixed_a_prime else r.fixed_category) + ("†" if r.fixed_strict_category != r.fixed_category else "")
    sc.text(bx.x0 + bx.w + 0.08, yc, tag, size=TICK, bold=True, w=0.3)
sc.text(bx.x0 + bx.w + 0.08, bx.y0 - 0.08, "Compatibility\nclass", size=TICK, bold=True, valign="bottom", w=0.8, h=0.24)
bx.spines(left=False)
bx.xticks([0.6, 0.8, 1, 1.25], ["0.6", "0.8", "1", "1.25"])
bx.xlabel("Relative effect per SD (95% CI)", dy=0.17)
ly2 = bx.y0 + bx.h + 0.48
sc.legend(bx0 - 0.5, ly2, [("Observational HR", dict(kind="s", fill="FFFFFF", stroke=DARK, s=0.06)),
                           ("Genetic RR, coloured by class", dict(kind="o", fill=A_COL, s=0.06))], size=TICK, gap=0.2)
sc.text(bx0 - 0.5, ly2 + 0.17, "† Not met under the strict criterion", size=TICK, w=2.5)

# ---------------- c  primary vs strict criterion, common denominator 25 ------------
cy = 4.05
sc.letter(0, cy, "c", "Primary vs. strict criterion (25 associated proteins)")
cx = Ax(sc, 1.05, cy + 0.32, 2.25, 0.5, (0, 25), (0, 2))
N = len(assoc)
prim = [("A", int((assoc.fixed_category == "A").sum()), A_COL),
        ("B", int((assoc.fixed_category == "B").sum()), B_COL)]
strict = [("A", int((assoc.fixed_strict_category == "A").sum()), A_COL),
          ("Strict not met", int((assoc.fixed_strict_category == "strict_A_threshold_unmet").sum()), A2_COL),
          ("B", int((assoc.fixed_strict_category == "B").sum()), B_COL)]
assert sum(k for _, k, _ in prim) == N and sum(k for _, k, _ in strict) == N
for i, (lab, segs) in enumerate([("Primary", prim), ("Strict", strict)]):
    yc = cx.y0 + (i + 0.5) * 0.25
    x = 0
    for _, k, fill in segs:
        if k:
            sc.rect(cx.fx(x), yc - 0.08, cx.fx(x + k) - cx.fx(x), 0.16, fill=fill)
            if k >= 4:
                sc.text(cx.fx(x) + 0.05, yc, f"{k}/{N} ({k / N:.0%})", size=TICK, w=1.2)
        x += k
    sc.text(cx.x0 - 0.06, yc, lab, size=TICK, align="right", w=0.9)
cx.spines(left=False)
cx.xticks([0, 6.25, 12.5, 18.75, 25], ["0", "25", "50", "75", "100"])
cx.xlabel("% of 25 observationally associated proteins", dy=0.17)
nB = int((assoc.fixed_category == "B").sum()); nS = int((assoc.fixed_strict_category == "strict_A_threshold_unmet").sum())
sc.legend(0.05, cx.y0 + cx.h + 0.48, [("A Observed magnitude not supported", dict(fill=A_COL))], size=TICK)
sc.items[-1]["w"] = 1.94
sc.legend(2.21, cx.y0 + cx.h + 0.48, [(f"B Inconclusive ({nB})", dict(fill=B_COL))], size=TICK)
sc.legend(0.05, cx.y0 + cx.h + 0.66, [(f"A, primary only; strict not met ({nS})", dict(fill=A2_COL))], size=TICK)
sc.text(0.05, cx.y0 + cx.h + 0.84, "C Compatible in direction and magnitude: 0 under both criteria", size=TICK, w=3.5)
sc.save(HERE / "build/fig3.json")
print(assoc[["gene", "fixed_hr", "genetic_or", "fixed_category", "fixed_strict_category", "fixed_a_prime"]].to_string())
