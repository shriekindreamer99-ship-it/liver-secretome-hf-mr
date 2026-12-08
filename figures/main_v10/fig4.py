"""Fig. 3 | Stage-1 hits, regional colocalization and published HF signals."""
import math
import pandas as pd
from figlib import *

sc = Scene(height=9.55)
KEY = {"APOH", "MST1"}  # loci with PP.H4 > 0.8 for HERMES2 HF
PLAT = {"deCODE": "deCODE", "UKB_PPP": "UKB-PPP"}

# ---------------- a  FDR hits ------------------------------------------------
hits = pd.read_csv(DATA / "Fig4/data/fdr_hits.csv")
sc.letter(0, 0.02, "a", "Stage-1 associations passing 5% FDR (12 pairs, 11 proteins)")
panels = [("LV mass", "β (SD of LV mass per SD)", (-0.26, 0.2), [-0.2, -0.1, 0, 0.1], False, 0),
          ("HERMES2 HF", "RR per SD of protein", (0.62, 1.38), [0.7, 1, 1.3], True, 1)]
for oc, xl, xlim, xt, log, ref_ in panels:
    d = hits[hits.outcome == oc].sort_values("estimate", ascending=False).reset_index(drop=True)
    x0 = 0.75 + (3.6 if log else 0)
    ax = Ax(sc, x0, 0.42, 1.15, 1.08, xlim, (0, len(d)), xlog=log)
    sc.text(x0, 0.33, oc, size=LABEL, bold=True, valign="bottom", h=0.12)
    ax.vline(1 if log else 0, stroke=MID, lw=0.5, dash="dash")
    sc.text(x0 + ax.w + 0.08, 0.33, "β (95% CI)" if not log else "RR (95% CI)", size=NOTE, color=DARK,
            valign="bottom", h=0.12)
    for i, r in d.iterrows():
        yc = ax.fy(len(d) - i - 0.5)
        col = BLUE if r.gene in KEY else INK
        sc.line(ax.fx(r.lo), yc, ax.fx(r.hi), yc, stroke=col, lw=0.8)
        sc.marker(ax.fx(r.estimate), yc, "s" if r.platform == "deCODE" else "o", s=0.065, fill=col)
        sc.text(ax.x0 - 0.06, yc, r.gene, size=TICK, bold=r.gene in KEY, color=col, align="right", w=0.8)
        est = f"{r.estimate:.3f} ({r.lo:.3f}, {r.hi:.3f})" if not log else f"{r.estimate:.2f} ({r.lo:.2f}–{r.hi:.2f})"
        sc.text(x0 + ax.w + 0.08, yc, minus(est), size=NOTE, color=col, w=1.4)
    ax.spines(left=False)
    ax.xticks(xt, [minus(f"{v:g}") for v in xt])
    ax.xlabel(xl, dy=0.17, size=TICK)

sc.legend(0.75, 1.98, [("deCODE", dict(kind="s", fill=INK, s=0.065)), ("UKB-PPP", dict(kind="o", fill=INK, s=0.065))],
          size=TICK, gap=0.25)

# ---------------- b  colocalization ------------------------------------------
co = pd.read_csv(DATA / "Fig4/data/coloc_posteriors.csv")
by = 2.25
sc.letter(0, by, "b", "Regional colocalization: 18 protein–assay regions × 3 outcomes (54 tests)")
keys = sorted({(g, p) for g, p in zip(co.gene, co.platform)}, key=lambda k: (k[0], k[1] != "deCODE"))
outs = [("lv_mass", "LV mass"), ("hermes", "HERMES2 HF"), ("finngen", "FinnGen R12 HF")]
gx0, gy0, cw, rh = 1.25, by + 1.15, 1.6, 0.135
# frozen grouping of the 54 tests (coloc_classes_54_relabelled.csv)
cls = pd.read_csv(DATA / "Fig4/data/coloc_classes_54_relabelled.csv")
po = cls[cls.grouping == "仅蛋白侧信号"]
cnt = [("Shared\nvariant", int((cls.grouping == "共享").sum()), BLUE, "FFFFFF"),
       ("Distinct\nvariants", int((cls.grouping == "不同变异").sum()), TERRA, "FFFFFF"),
       ("Protein side\nonly", int((po.group_display_note == "H1 > 0.8").sum()), HCOL["H1"], INK),
       ("Weak regional\nevidence", int(po.group_display_note.str.startswith("H0").sum()), HCOL["H0"], INK),
       ("Indeterminate", int((cls.grouping == "后验分散").sum()), "FFFFFF", INK)]
assert sum(c[1] for c in cnt) == 54, cnt
bx0, bw, byy = gx0, 3 * cw + 0.84, by + 0.4
x = bx0
for lab, k_, fill, tc in cnt:
    w_ = bw * k_ / 54
    sc.rect(x, byy, w_, 0.2, fill=fill, stroke=MID if fill == "FFFFFF" else None, lw=0.4,
            dash="sysDot" if fill == "FFFFFF" else None)
    sc.text(x + w_ / 2, byy + 0.1, str(k_), size=TICK, bold=True, color=tc, align="center", w=0.4)
    sc.text(x + w_ / 2, byy + 0.24, lab, size=NOTE, color=DARK, align="center", valign="top", w=max(w_, 0.9), h=0.24)
    x += w_
sc.text(bx0 - 0.06, byy + 0.1, "54 tests", size=TICK, bold=True, align="right", w=0.9)
for j, (o, lab) in enumerate(outs):
    ax = Ax(sc, gx0 + j * (cw + 0.42), gy0, cw, rh * len(keys), (0, 1), (0, len(keys)))
    sc.text(ax.x0, gy0 - 0.06, lab, size=TICK, bold=True, valign="bottom", h=0.12)
    for i, (g, p) in enumerate(keys):
        r = co[(co.gene == g) & (co.platform == p) & (co.outcome == o)].iloc[0]
        y = gy0 + i * rh + 0.015
        x = 0.0
        for H in ["H0", "H1", "H2", "H3", "H4"]:
            v = float(r[f"PP.{H}"])
            if v > 0.002:
                sc.rect(ax.fx(x), y, ax.fx(x + v) - ax.fx(x), rh - 0.03, fill=HCOL[H])
            x += v
        if r["PP.H4"] > 0.8:
            sc.text(ax.fx(1) + 0.03, y + (rh - 0.03) / 2, f"{r['PP.H4']:.3f}", size=NOTE, color=BLUE, bold=True, w=0.4)
    ax.spines(left=False)
    ax.xticks([0, 0.5, 1], ["0", "0.5", "1"])
    if j == 1:
        ax.xlabel("Posterior probability", dy=0.17, size=TICK)
for i, (g, p) in enumerate(keys):
    yc = gy0 + (i + 0.5) * rh
    first = i == 0 or keys[i - 1][0] != g
    if first:
        sc.text(0.05, yc, g, size=TICK, bold=g in KEY, color=BLUE if g in KEY else INK, w=0.6)
    sc.text(gx0 - 0.06, yc, PLAT[p], size=NOTE, color=DARK, align="right", w=0.6)
    if first and i:
        sc.line(0.05, gy0 + i * rh, gx0 + 3 * cw + 0.84, gy0 + i * rh, stroke=PALE, lw=0.4)
ly = gy0 + rh * len(keys) + 0.42
sc.legend(0.3, ly, [("H0 no association", dict(fill=HCOL["H0"], stroke=LIGHT)),
                     ("H1 protein only", dict(fill=HCOL["H1"])),
                     ("H2 outcome only", dict(fill=HCOL["H2"]))], size=NOTE, gap=0.25)
sc.legend(0.3, ly + 0.2, [("H3 distinct variants", dict(fill=HCOL["H3"])),
                     ("H4 shared variant", dict(fill=HCOL["H4"]))], size=NOTE, gap=0.22)
sc.text(gx0 + 3 * cw + 0.84, ly + 0.2, "Values: PP.H4 > 0.8", size=NOTE, color=BLUE, align="right", w=2)

# ---------------- c  published strong HF signals -----------------------------
cy = ly + 0.42
sc.letter(0, cy, "c", "Previously reported HF signals with strong colocalization (Rasooly et al., 2023)")
ref = pd.read_csv(DATA / "Fig4/data/hf_positive_reference_effects.csv")
# published OR (95% CI) and PP.H4: Rasooly et al. 2023, Table 2
PUB = {"APOH": (0.96, 0.94, 0.98, 0.89), "APOC3": (1.19, 1.11, 1.28, 0.99), "ITIH4": (1.13, 1.07, 1.17, 0.97)}
# current estimates: frozen lead if estimable, else best same-assay alternative
rows = []
for g in ["APOH", "APOC3", "ITIH4"]:
    o, lo, hi, h4 = PUB[g]
    rows.append((g, "Rasooly et al. 2023", o, lo, hi, "pub", f"PP.H4 {h4:.2f}"))
    for oc, lab in [("HERMES2 HF", "HERMES2 HF"), ("FinnGen R12 HF", "FinnGen R12 HF")]:
        d = ref[(ref.gene == g) & (ref.outcome == oc) & ref.OR.notna()]
        lead = d[d.role == "frozen_lead"]
        if len(lead):
            r, kind, note = lead.iloc[0], "lead", "Stage 1 lead"
        else:
            r, kind, note = d[d.role == "same_assay_cis"].iloc[0], "alt", f"alternative {d[d.role == 'same_assay_cis'].iloc[0].rsid}"
        if g == "APOH" and oc == "HERMES2 HF":
            note = "Stage 1 lead, PP.H4 0.998"
        rows.append((g, lab, r.OR, r.OR_low, r.OR_high, kind, note))
RG = 0.17; GG = 0.08
ax = Ax(sc, 1.95, cy + 0.42, 2.2, RG * len(rows) + 2 * GG, (0.8, 1.75), (0, len(rows)), xlog=True)
ax.vline(1, stroke=MID, lw=0.5, dash="dash")
sc.text(ax.x0 + ax.w + 0.15, cy + 0.34, "Estimate (95% CI)", size=NOTE, color=DARK, valign="bottom", h=0.12)
sc.text(ax.x0 + ax.w + 1.25, cy + 0.34, "Instrument", size=NOTE, color=DARK, valign="bottom", h=0.12)
for i, (g, lab, o, lo, hi, kind, note) in enumerate(rows):
    yc = ax.y0 + (i + 0.5) * RG + (i // 3) * GG
    col = MID if kind == "pub" else (BLUE if g == "APOH" else INK)
    if i % 3 == 0:
        sc.text(0.05, yc, g, size=TICK, bold=True, color=BLUE if g == "APOH" else INK, w=0.6)
        if i:
            sc.line(0.05, yc - RG / 2 - GG / 2, 6.95, yc - RG / 2 - GG / 2, stroke=PALE, lw=0.4)
    sc.text(ax.x0 - 0.08, yc, lab, size=NOTE, color=DARK, align="right", w=1.3)
    sc.line(ax.fx(lo), yc, ax.fx(hi), yc, stroke=col, lw=0.8)
    if kind == "alt":
        sc.marker(ax.fx(o), yc, "o", s=0.065, fill="FFFFFF", stroke=col, lw=0.8)
    else:
        sc.marker(ax.fx(o), yc, "s" if kind == "pub" else "o", s=0.065, fill=col)
    sc.text(ax.x0 + ax.w + 0.15, yc, f"{o:.2f} ({lo:.2f}–{hi:.2f})", size=NOTE, color=INK if kind == "pub" else col, w=1.1)
    sc.text(ax.x0 + ax.w + 1.25, yc, note, size=NOTE, color=DARK, w=1.7)
ax.spines(left=False)
ax.xticks([0.8, 1, 1.2, 1.5], ["0.8", "1", "1.2", "1.5"])
ax.xlabel("Effect on HF per SD (OR or RR)", dy=0.17, size=TICK)
sc.legend(1.95, ax.y0 + ax.h + 0.47, [("Published", dict(kind="s", fill=MID)),
                                      ("Stage 1 lead", dict(kind="o", fill=INK))], size=NOTE, gap=0.25)
sc.legend(1.95, ax.y0 + ax.h + 0.67, [("Alternative same-assay instrument (Stage 1 lead missing; not colocalized)",
                                       dict(kind="o", fill="FFFFFF", stroke=INK))], size=NOTE)
sc.items[-1]["w"] = 4.20
sc.save(HERE / "build/fig4.json")
