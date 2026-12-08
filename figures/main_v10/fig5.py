"""Fig. 4 | APOH regional association and colocalization."""
import math
import numpy as np
import pandas as pd
from figlib import *

sc = Scene(height=6.05)


def mix(c1, c2, t):
    a = [int(c1[i:i + 2], 16) for i in (0, 2, 4)]
    b = [int(c2[i:i + 2], 16) for i in (0, 2, 4)]
    return "".join(f"{round(x + (y - x) * t):02X}" for x, y in zip(a, b))


# The restricted regional inputs are optional. The published plotting scene includes only the marks in panel A.
panel_dir = DATA / "Fig5/data"
if all((panel_dir / name).is_file() for name in ("APOH_region.csv", "Fig4_ld_plot_row_map.csv",
                                                "Fig4_ld_r2.csv", "Fig4_decode_underflow.csv")):
    # ---------------- a  regional associations, LocusZoom-style -------------------
    reg = pd.read_csv(DATA / "Fig5/data/APOH_region.csv")
    rmap = pd.read_csv(DATA / "Fig5/data/Fig4_ld_plot_row_map.csv")
    ld = pd.read_csv(DATA / "Fig5/data/Fig4_ld_r2.csv")
    uf = pd.read_csv(DATA / "Fig5/data/Fig4_decode_underflow.csv")
    assert (rmap.track.values == reg.track.values).all() and (rmap.pos_grch38.values == reg.pos_grch38.values).all()
    reg["r2"] = rmap.ld_csv_row.map(lambda i: ld.r2_with_rs1801689.iloc[int(i) - 1] if pd.notna(i) else np.nan).values
    # deCODE P reported as 0: -log10(P) recomputed from Z = beta/SE (display only)
    fix = dict(zip(uf.pos_grch38, uf.neg_log10_p_from_z))
    dmask = (reg.track == "deCODE APOH pQTL") & ~np.isfinite(reg.neg_log10_p)
    reg.loc[dmask, "neg_log10_p"] = reg.loc[dmask, "pos_grch38"].map(fix)
    assert np.isfinite(reg.neg_log10_p).all()
    mis = pd.read_csv(DATA / "Fig5/data/missense_variant.csv").iloc[0]
    MPOS = int(mis.pos_hg38)
    LDBINS = [(0.8, 1.01, "D7263D", "0.8–1"), (0.6, 0.8, "F49D37", "0.6–0.8"), (0.4, 0.6, "3BB273", "0.4–0.6"),
              (0.2, 0.4, "5AB4E5", "0.2–0.4"), (0.0, 0.2, "2D3C8C", "<0.2")]
    NA_COL = "C4C9CC"


    def ldcol(v):
        if pd.isna(v): return NA_COL
        for lo, hi, c, _ in LDBINS:
            if lo <= v < hi: return c
        return NA_COL


    sc.letter(0, 0.02, "a", "APOH region (chr17, ±500 kb around rs1801689)")
    tracks = [("deCODE APOH pQTL", "deCODE APOH pQTL", 750, [0, 250, 500, 750]),
              ("UKB-PPP APOH pQTL", "UKB-PPP APOH pQTL", 1000, [0, 500, 1000]),
              ("HERMES2 HF GWAS", "HERMES2 HF", 7.5, [0, 2, 4, 6])]
    xlim = (reg.pos_grch38.min() / 1e6, reg.pos_grch38.max() / 1e6)
    X0, W, TH, GAP = 0.62, 5.3, 0.72, 0.1
    thin_log = {}
    for k, (tr, lab, ymax, yt) in enumerate(tracks):
        y0 = 0.4 + k * (TH + GAP)
        ax = Ax(sc, X0, y0, W, TH, xlim, (0, ymax))
        d = reg[reg.track == tr].copy()
        d["x"] = d.pos_grch38 / 1e6
        d["y"] = d.neg_log10_p
        d["col"] = d.r2.map(ldcol)
        # display thinning: one point per (0.8 pt x 0.8 pt) cell and LD colour; index variant drawn separately
        cell_x, cell_y = W / 0.011, TH / 0.011
        d["cx"] = ((d.x - xlim[0]) / (xlim[1] - xlim[0]) * cell_x).astype(int)
        d["cy"] = (d.y / ymax * cell_y).astype(int)
        keep = d[d.pos_grch38 != MPOS].drop_duplicates(["cx", "cy", "col"])
        thin_log[tr] = (len(d), len(keep))
        order = {NA_COL: 0, "2D3C8C": 1, "5AB4E5": 2, "3BB273": 3, "F49D37": 4, "D7263D": 5}
        keep = keep.assign(o=keep.col.map(order)).sort_values("o")
        for _, r in keep.iterrows():
            low = r.col in (NA_COL, "2D3C8C")
            sc.marker(ax.fx(r.x), ax.fy(r.y), "o", s=0.022 if low else 0.036, fill=r.col, **({"alpha": 0.45} if low else {}))
        m = d[d.pos_grch38 == MPOS].iloc[0]
        ax.vline(MPOS / 1e6, stroke=PURPLE, lw=0.5, dash="dash")
        sc.marker(ax.fx(m.x), ax.fy(m.y), "d", s=0.09, fill=PURPLE, stroke="FFFFFF", lw=0.4)
        ax.spines()
        ax.yticks(yt)
        sc.text(X0 + 0.08, y0 + 0.02, lab, size=TICK, bold=True, valign="top", h=0.13)
        if k == 0:
            sc.text(ax.fx(m.x) - 0.08, ax.fy(m.y), "rs1801689\n(APOH missense)", size=NOTE, color=PURPLE, align="right",
                    w=1, h=0.22)
        if k == 2:
            ax.xticks([65.8, 66.0, 66.2, 66.4, 66.6], ["65.8", "66.0", "66.2", "66.4", "66.6"])
            ax.xlabel("Chromosome 17 position (Mb, GRCh38)", dy=0.2, size=TICK)
        else:
            ax.xticks([65.8, 66.0, 66.2, 66.4, 66.6], [""] * 5)
    Ax(sc, X0, 0.4, W, 3 * TH + 2 * GAP, xlim, (0, 1)).ylabel("−log₁₀(P)", dx=0.4, size=TICK)
    # LD legend
    lx, ly = X0 + W + 0.25, 0.55
    sc.text(lx, ly, "r² with\nrs1801689", size=NOTE, bold=True, w=0.9, h=0.24)
    for i, (lo, hi, c, labl) in enumerate(LDBINS + [(None, None, NA_COL, "not in panel /\nundefined")]):
        yy = ly + 0.3 + i * 0.17
        sc.marker(lx + 0.04, yy, "o", s=0.07, fill=c)
        sc.text(lx + 0.13, yy, labl, size=NOTE, color=DARK, w=0.9, h=0.25)
    sc.marker(lx + 0.04, ly + 0.3 + 6 * 0.17 + 0.08, "d", s=0.09, fill=PURPLE)
    sc.text(lx + 0.13, ly + 0.3 + 6 * 0.17 + 0.08, "Index variant", size=NOTE, color=DARK, w=0.9)

else:
    frozen_panel = json.loads((panel_dir / "panel_a_display.json").read_text())
    sc.items.extend(frozen_panel["items"])
    thin_log = frozen_panel["thin_log"]

# ---------------- b  colocalization heatmap ----------------------------------
hm = pd.read_csv(DATA / "Fig5/data/APOH_coloc_heatmap.csv")
by = 3.15
sc.letter(0, by, "b", "APOH colocalization (PP.H4)")
# v9: niHF, DCM and CAD (earlier analysis, ±1 Mb window) moved to the supplement
groups = [("Heart failure", ["HERMES2 HF", "FinnGen R12 HF"]),
          ("Lipids", ["ApoB", "LDL-C", "TG"])]
hx0, hy0, cw, rh = 1.95, by + 0.45, 0.62, 0.15
for j, p in enumerate(["deCODE", "UKB_PPP"]):
    sc.text(hx0 + (j + 0.5) * cw, hy0 - 0.05, p.replace("_", "-"), size=TICK, align="center", valign="bottom",
            w=cw, h=0.12, bold=True)
row = 0
for gi, (gname, traits) in enumerate(groups):
    if gi: row += 0.3
    g0 = hy0 + row * rh
    for t in traits:
        yc = hy0 + (row + 0.5) * rh
        sc.text(hx0 - 0.06, yc, "CAD" if t.startswith("Coronary") else t, size=TICK, align="right", w=1.0)
        for j, p in enumerate(["deCODE", "UKB_PPP"]):
            r = hm[(hm.trait == t) & (hm.platform == p)].iloc[0]
            x = hx0 + j * cw
            if pd.isna(r.pp_h4):
                sc.rect(x + 0.01, hy0 + row * rh + 0.01, cw - 0.02, rh - 0.02, fill="FFFFFF", stroke=LIGHT, lw=0.4,
                        dash="sysDot")
                sc.text(x + cw / 2, yc, "no data", size=NOTE, color=INK, align="center", w=cw)
                continue
            v = float(r.pp_h4)
            sc.rect(x + 0.01, hy0 + row * rh + 0.01, cw - 0.02, rh - 0.02, fill=mix("F4F4F4", BLUE, v))
            lab = "<0.001" if v < 0.001 else (">0.999" if v > 0.999 else f"{v:.3f}")
            sc.text(x + cw / 2, yc, lab, size=NOTE, align="center", w=cw, color="FFFFFF" if v > 0.55 else INK)
        row += 1
    g1 = hy0 + row * rh
    sc.line(0.1, g0 + 0.02, 0.1, g1 - 0.02, stroke=MID, lw=0.5)
    sc.text(0.15, (g0 + g1) / 2, gname, size=NOTE, color=DARK, w=0.85)
# colour bar
cbx, cby = hx0, hy0 + row * rh + 0.2
for i in range(20):
    sc.rect(cbx + i * (2 * cw / 20), cby, 2 * cw / 20 + 0.002, 0.07, fill=mix("F4F4F4", BLUE, (i + 0.5) / 20))
for v in [0, 0.5, 1]:
    sc.text(cbx + v * 2 * cw, cby + 0.1, f"{v:g}", size=NOTE, align="center", valign="top", w=0.3, h=0.1)
sc.text(cbx + cw, cby + 0.22, "PP.H4", size=NOTE, align="center", valign="top", w=0.6, h=0.1, color=DARK)

# ---------------- c  prior sensitivity ---------------------------------------
ps = pd.read_csv(DATA / "Fig5/data/APOH_prior_sensitivity.csv")
sc.letter(3.75, by, "c", "Sensitivity of HF PP.H4 to the shared prior")
ax = Ax(sc, 4.3, by + 0.42, 2.55, 1.6, (7e-7, 1.4e-4), (0, 1), xlog=True)
for v in [0.2, 0.4, 0.6]:
    ax.hline(v, stroke=PALE, lw=0.4)
ax.hline(0.8, stroke=INK, lw=0.4, dash="sysDot")
for oc, col, dash in [("hermes", BLUE, None), ("finngen", MID, "dash")]:
    for p, mk in [("deCODE", "o"), ("UKB_PPP", "s")]:
        d = ps[(ps.outcome == oc) & (ps.platform == p)].sort_values("p12_effective")
        sc.path([(ax.fx(a), ax.fy(b)) for a, b in zip(d.p12_effective, d["PP.H4"])], stroke=col, lw=0.9, dash=dash)
        for a, b in zip(d.p12_effective, d["PP.H4"]):
            sc.marker(ax.fx(a), ax.fy(b), mk, s=0.055, fill=col if p == "deCODE" else "FFFFFF", stroke=col, lw=0.7)
ax.spines()
ax.xticks([1e-6, 3e-6, 1e-5, 3e-5, 1e-4], ["10⁻⁶", "3×10⁻⁶", "10⁻⁵", "3×10⁻⁵", "10⁻⁴"])
ax.yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0], ["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
ax.xlabel("Shared-variant prior p12 (baseline 10⁻⁵)", dy=0.17, size=TICK)
ax.ylabel("PP.H4", dx=0.3, size=TICK)
ly = by + 2.5
sc.legend(4.3, ly, [("HERMES2 HF", dict(kind="line", stroke=BLUE)),
                    ("FinnGen R12 HF", dict(kind="line", stroke=MID, dash="dash"))], size=NOTE, gap=0.25)
sc.legend(4.3, ly + 0.15, [("deCODE", dict(kind="o", fill=INK, s=0.055)),
                           ("UKB-PPP", dict(kind="s", fill="FFFFFF", stroke=INK, s=0.055))], size=NOTE, gap=0.25)
sc.save(HERE / "build/fig5.json")
print(thin_log)
