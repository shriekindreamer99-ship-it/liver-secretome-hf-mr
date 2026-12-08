"""Fig. 5 | Tissue expression and MST1 tissue attribution."""
import pandas as pd
from figlib import *

sc = Scene(height=4.95)


def mix(c1, c2, t):
    a = [int(c1[i:i + 2], 16) for i in (0, 2, 4)]
    b = [int(c2[i:i + 2], 16) for i in (0, 2, 4)]
    return "".join(f"{round(x + (y - x) * t):02X}" for x, y in zip(a, b))


# ---------------- a  GTEx expression -----------------------------------------
gx = pd.read_csv(DATA / "Fig6/data/GTEx_expression.csv")
sc.letter(0, 0.02, "a", "Bulk expression of the 16 stage-2 genes (GTEx v8)")
tis = [("liver_log2_TPM1", "Liver"), ("left_ventricle_log2_TPM1", "Left\nventricle"),
       ("atrial_appendage_log2_TPM1", "Atrial\nappendage")]
# display wording for the frozen descriptive grades (definitions unchanged)
GRADE = {"Supports circulating route": dict(kind="o", fill=BLUE, label="Expression compatible\nwith hepatic origin"),
         "Local production possible": dict(kind="o", fill="FFFFFF", stroke=BLUE, label="Local cardiac\nexpression possible"),
         "Insufficient descriptive evidence": dict(kind="o", fill=LIGHT, label="Insufficient\ndescriptive evidence")}
VMAX = 14
x0, y0, cw, rh = 0.75, 0.75, 0.6, 0.17
for j, (_, lab) in enumerate(tis):
    sc.text(x0 + (j + 0.5) * cw, y0 - 0.04, lab, size=NOTE, align="center", valign="bottom", w=cw + 0.1, h=0.2,
            color=DARK)
sc.text(x0 + 3 * cw + 0.22, y0 - 0.04, "Grade", size=NOTE, align="center", valign="bottom", w=0.6, h=0.14, color=DARK)
for i, r in gx.iterrows():
    yc = y0 + (i + 0.5) * rh
    key = r.gene in ("APOH", "MST1")
    sc.text(x0 - 0.06, yc, r.gene, size=TICK, align="right", w=0.7, bold=key, color=BLUE if key else INK)
    for j, (col, _) in enumerate(tis):
        v = float(r[col])
        sc.rect(x0 + j * cw + 0.008, y0 + i * rh + 0.008, cw - 0.016, rh - 0.016, fill=mix("F4F4F4", BLUE, min(v / VMAX, 1)))
    g = GRADE[r.grade_en]
    sc.marker(x0 + 3 * cw + 0.22, yc, "o", s=0.075, fill=g["fill"], stroke=g.get("stroke"), lw=0.7)
cby = y0 + len(gx) * rh + 0.14
for i in range(20):
    sc.rect(x0 + i * (3 * cw / 20), cby, 3 * cw / 20 + 0.002, 0.065, fill=mix("F4F4F4", BLUE, (i + 0.5) / 20))
for v in [0, 7, 14]:
    sc.text(x0 + v / VMAX * 3 * cw, cby + 0.09, str(v), size=NOTE, align="center", valign="top", w=0.3, h=0.1)
sc.text(x0 + 1.5 * cw, cby + 0.2, "log₂(TPM + 1)", size=NOTE, align="center", valign="top", w=1, h=0.1, color=DARK)
lx, ly0 = 0.1, cby + 0.55
sc.text(lx, ly0, "Grade", size=NOTE, bold=True, color=DARK, w=1.5)
for k, (lab, st) in enumerate(GRADE.items()):
    yy = ly0 + 0.2 + k * 0.19
    sc.marker(lx + 0.04, yy, "o", s=0.07, fill=st["fill"], stroke=st.get("stroke"), lw=0.7)
    sc.text(lx + 0.13, yy, st["label"].replace("\n", " "), size=NOTE, color=DARK, w=2.8, h=0.16)

# ---------------- b  MST1 marginal prior sensitivity -------------------------
mp = pd.read_csv(DATA / "Fig6/data/MST1_marginal_priors.csv")
bx = 3.75
sc.letter(bx - 0.3, 0.02, "b", "MST1: liver eQTL vs. circulating pQTL")
ax = Ax(sc, bx + 0.2, 0.55, 2.95, 1.05, (7e-7, 1.4e-4), (0, 1), xlog=True)
sc.text(ax.x0, 0.42, "Marginal liver eQTL signal, five priors", size=TICK, valign="bottom", h=0.14, w=3)
ax.hline(0.8, stroke=INK, lw=0.4, dash="sysDot")
for p, mk in [("deCODE", "o"), ("UKB_PPP", "s")]:
    d = mp[mp.platform == p].sort_values("p12_effective")
    sc.path([(ax.fx(a), ax.fy(b)) for a, b in zip(d.p12_effective, d.pp_h4)], stroke=BLUE, lw=0.9,
            dash=None if p == "deCODE" else "dash")
    for a, b in zip(d.p12_effective, d.pp_h4):
        sc.marker(ax.fx(a), ax.fy(b), mk, s=0.055, fill=BLUE if p == "deCODE" else "FFFFFF", stroke=BLUE, lw=0.7)
ax.spines()
ax.xticks([1e-6, 3e-6, 1e-5, 3e-5, 1e-4], ["10⁻⁶", "3×10⁻⁶", "10⁻⁵", "3×10⁻⁵", "10⁻⁴"])
ax.yticks([0, 0.4, 0.8, 1.0], ["0", "0.4", "0.8", "1.0"])
ax.xlabel("Shared-variant prior p12", dy=0.15, size=TICK)
ax.ylabel("PP.H4", dx=0.38, size=TICK)
sc.legend(ax.x0 + 1.3, ax.fy(0.15), [("deCODE", dict(kind="line", stroke=BLUE, marker="o")),
                                      ("UKB-PPP", dict(kind="line", stroke=BLUE, dash="dash", marker="s", mfill="FFFFFF"))],
          size=NOTE, gap=0.15)

# ---------------- c  marginal vs conditionally isolated liver signals ----------
cp = pd.read_csv(DATA / "Fig6/data/MST1_conditional_posteriors.csv")
mg = mp[mp.p12_effective.round(12) == 1e-5]
cy = 2.05
sc.letter(bx - 0.3, cy, "c", "MST1 at p12 = 10⁻⁵: marginal vs. isolated liver signals")
rows = []
for p in ["deCODE", "UKB_PPP"]:
    r = mg[mg.platform == p].iloc[0]
    rows.append(("Marginal", "", p, [r.pp_h0, r.pp_h1, r.pp_h2, r.pp_h3, r.pp_h4]))
for s_, g in cp.groupby("signal", sort=True):
    for p in ["deCODE", "UKB_PPP"]:
        r = g[g.platform == p].iloc[0]
        rows.append((f"Signal {int(s_.split(':')[0])}", r.lead_rsid, p, [r.pp_h0, r.pp_h1, r.pp_h2, r.pp_h3, r.pp_h4]))
RH = 0.19
ax = Ax(sc, bx + 1.4, cy + 0.38, 1.55, RH * len(rows), (0, 1), (0, len(rows)))
sc.text(ax.fx(1) + 0.05, cy + 0.3, "PP.H4", size=NOTE, color=DARK, w=0.4)
for i, (grp, rsid, p, pp) in enumerate(rows):
    y = ax.y0 + i * RH + 0.025
    x = 0
    for H, v in zip(["H0", "H1", "H2", "H3", "H4"], pp):
        v = float(v)
        if v > 0.002:
            sc.rect(ax.fx(x), y, ax.fx(x + v) - ax.fx(x), RH - 0.05, fill=HCOL[H])
        x += v
    h4 = float(pp[4])
    lab = f"{h4:.3f}" if h4 >= 0.01 else f"{h4:.3f}"
    if 0.795 <= h4 < 0.8:
        lab = f"{h4:.4f}"
    sc.text(ax.fx(1) + 0.05, y + (RH - 0.05) / 2, lab, size=NOTE, color=BLUE if h4 > 0.5 else DARK,
            bold=h4 > 0.5, w=0.5)
    sc.text(ax.x0 - 0.05, y + (RH - 0.05) / 2, "UKB-PPP" if p == "UKB_PPP" else p, size=NOTE, color=DARK,
            align="right", w=0.6)
    if p == "deCODE":
        sc.text(bx - 0.4, y + RH - 0.03, grp, size=NOTE, bold=True, w=0.9, h=0.12)
        if rsid:
            sc.text(bx - 0.4, y + RH + 0.08, rsid, size=NOTE, color=DARK, w=0.9, h=0.12)
        if i:
            sc.line(bx - 0.4, y - 0.03, ax.fx(1) + 0.5, y - 0.03, stroke=PALE if i != 2 else MID, lw=0.4 if i != 2 else 0.6)
ax.spines(left=False)
ax.xticks([0, 0.5, 1], ["0", "0.5", "1"])
ax.xlabel("Posterior probability", dy=0.17, size=TICK)
sc.legend(bx - 0.4, ax.y0 + ax.h + 0.5, [("H0", dict(fill=HCOL["H0"], stroke=LIGHT)), ("H1", dict(fill=HCOL["H1"])),
                                         ("H2", dict(fill=HCOL["H2"])), ("H3", dict(fill=HCOL["H3"])),
                                         ("H4", dict(fill=HCOL["H4"]))], size=NOTE, gap=0.12)
sc.text(bx - 0.4, ax.y0 + ax.h + 0.68, "H0 and H2 < 0.002 in every row", size=NOTE, w=2.5)
sc.save(HERE / "build/fig6.json")
