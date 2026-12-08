"""Fig. 1 | Study design and instrument coverage (native editable shapes)."""
import pandas as pd
from figlib import *

sc = Scene(height=6.05)

# ---------------- a  study design (layout after the paper-desk template "ecosystem-assessment") ----
sc.letter(0.0, 0.02, "a", "Study design")
STEP = "B0243B"     # step label colour
BOXF = "DCEBF7"     # light blue box fill
TOP, H = 0.3, 2.2


def container(x, w, n, title):
    sc.rect(x, TOP, w, H, fill=None, stroke=INK, lw=0.75, dash="dashDot")
    sc.runs(x + 0.08, TOP + 0.16, [dict(text=f"Step {n}: ", bold=True, italic=True, color=STEP),
                                    dict(text=title, bold=True, italic=True)], size=TITLE, w=w - 0.1, h=0.18)


def bx(x, y, w, h, text, bold_first=True, accent=False, fill=BOXF, dashed=False):
    lines = text.split("\n")
    runs = [dict(text=l, bold=(i == 0 and bold_first), br=i < len(lines) - 1) for i, l in enumerate(lines)]
    sc.rect(x, y, w, h, fill=fill, stroke=BLUE if accent else INK, lw=1.2 if accent else 0.5,
            dash="dash" if dashed else None)
    sc.runs(x + w / 2, y + h / 2, runs, size=TICK, align="center", w=w - 0.04, h=h - 0.02)


def elbow_split(xs, y_from, y_to, x_from):
    """bracket from one parent (x_from, y_from) down to children at xs, y_to"""
    ym = (y_from + y_to) / 2
    sc.line(x_from, y_from, x_from, ym, lw=0.6)
    sc.line(min(xs), ym, max(xs), ym, lw=0.6)
    for x in xs:
        sc.line(x, ym, x, y_to, lw=0.6, arrow=True)


def elbow_join(xs, y_from, y_to, x_to):
    ym = (y_from + y_to) / 2
    for x in xs:
        sc.line(x, y_from, x, ym, lw=0.6)
    sc.line(min(xs), ym, max(xs), ym, lw=0.6)
    sc.line(x_to, ym, x_to, y_to, lw=0.6, arrow=True)


W3, GAPX = 2.14, 0.28
xs3 = [0.03, 0.03 + W3 + GAPX, 0.03 + 2 * (W3 + GAPX)]
for i in range(2):
    ax_ = xs3[i] + W3 + 0.04
    sc.add(t="rightArrow", x=ax_, y=TOP + H / 2 - 0.12, w=GAPX - 0.08, h=0.24, fill=BLUE_L, stroke=None, lw=0)

# Step 1 · candidate pool
x0 = xs3[0]
container(x0, W3, 1, "Candidate pool")
bx(x0 + 0.18, TOP + 0.36, W3 - 0.36, 0.44, "141 candidates\nHPA liver-enriched secreted\nproteins, incl. 7 anchors")
cw_, cg = 0.62, 0.08
cx0 = x0 + (W3 - 3 * cw_ - 2 * cg) / 2
kids = [("117\nprimary\ncis-pQTL", True), ("5\nsupple-\nmental", False),
        ("19\nexcluded\nno IV", False)]
ky = TOP + 1.06
for k, (t, acc) in enumerate(kids):
    bx(cx0 + k * (cw_ + cg), ky, cw_, 0.7, t, accent=acc, fill=BOXF if acc else "FFFFFF")
elbow_split([cx0 + k * (cw_ + cg) + cw_ / 2 for k in range(3)], TOP + 0.8, ky, x0 + W3 / 2)
sc.text(x0 + W3 / 2, TOP + 1.98, "Primary set carried to Stage 1", size=TICK, align="center", w=W3, italic=True)

# Step 2 · stage-1 screen
x0 = xs3[1]
container(x0, W3, 2, "Stage-1 screen")
bx(x0 + 0.18, TOP + 0.36, W3 - 0.36, 0.3, "117 proteins × lead cis-pQTL", bold_first=False)
ow = 0.88
ox = [x0 + 0.15, x0 + W3 - 0.15 - ow]
for k, t in enumerate(["LV mass\nBH, 117 tests", "HERMES2 HF\nBH, 117 tests"]):
    bx(ox[k], TOP + 0.86, ow, 0.36, t)
elbow_split([o + ow / 2 for o in ox], TOP + 0.66, TOP + 0.86, x0 + W3 / 2)
bx(x0 + 0.18, TOP + 1.42, W3 - 0.36, 0.36, "12 FDR hits = 11 proteins\n(ITIH3 for both outcomes)", accent=True)
elbow_join([o + ow / 2 for o in ox], TOP + 1.22, TOP + 1.42, x0 + W3 / 2)
sc.text(x0 + W3 / 2, TOP + 1.98, "Wald ratio; 5% FDR per outcome", size=TICK, align="center", w=W3, italic=True)

# Step 3 · stage-2 follow-up
x0 = xs3[2]
container(x0, W3, 3, "Stage-2 follow-up")
bx(x0 + 0.12, TOP + 0.36, W3 - 0.24, 0.36, "16 proteins\n11 FDR ∪ 6 anchors")
ow = 0.92
ox = [x0 + 0.12, x0 + W3 - 0.12 - ow]
bx(ox[0], TOP + 0.92, ow, 0.56, "Multi-SNP\nMR where\npossible")
bx(ox[1], TOP + 0.92, ow, 0.56, "Colocal-\nization\n54 tests")
elbow_split([o + ow / 2 for o in ox], TOP + 0.72, TOP + 0.92, x0 + W3 / 2)
bx(x0 + 0.12, TOP + 1.7, W3 - 0.24, 0.4, "FinnGen R12 HF\nfollow-up", fill="FBE9E7")
elbow_join([o + ow / 2 for o in ox], TOP + 1.48, TOP + 1.7, x0 + W3 / 2)

# preliminary gate, under step 1 (did not pass)
gy = TOP + H + 0.12
GH = 0.62
sc.rect(xs3[0], gy, W3, GH, fill="FFFFFF", stroke=INK, lw=0.5, dash="dash")
sc.runs(xs3[0] + W3 / 2, gy + GH / 2, [dict(text="Liver-fat criterion for mediation", bold=True, br=True),
        dict(text="MRI liver fat and NAFLD → LV mass", br=True), dict(text="not met; mediation layer dropped")],
        size=TICK, align="center", w=W3 - 0.1, h=GH - 0.04)

# Step 4: observational–genetic comparison, fed by the Stage-1 HERMES2 HF estimates
ox0, ow4 = xs3[1], xs3[2] + W3 - xs3[1]
sc.rect(ox0, gy, ow4, GH, fill=None, stroke=INK, lw=0.75, dash="dashDot")
sc.runs(ox0 + 0.08, gy + 0.14, [dict(text="Step 4: ", bold=True, italic=True, color=STEP),
        dict(text="Observational–genetic comparison", bold=True, italic=True)], size=TITLE, w=ow4 - 0.1, h=0.18)
sc.runs(ox0 + 0.08, gy + 0.42, [dict(text="All 98 Stage-1 HERMES2 HF-testable proteins vs. incident-HF HRs from ARIC and", br=True),
        dict(text="HUNT (Shah et al. 2024): 89 paired; comparison rules specified before analysis")],
        size=TICK, w=ow4 - 0.1, h=0.32)
# arrow from the Stage-1 HERMES2 HF test set (not the FDR hits) down into Step 4
hx = xs3[1] + W3 - 0.15           # right edge of the HERMES2 HF box
hy = TOP + 0.86 + 0.18            # its vertical centre
rx = hx + 0.08
sc.line(hx, hy, rx, hy, lw=0.75)
sc.line(rx, hy, rx, gy, lw=0.75, arrow=True)

# ---------------- B  instrument coverage -----------------------------------
by = 3.5
sc.letter(0.0, by - 0.12, "b", "Instrument coverage with the frozen lead variant")
cov = pd.read_csv(DATA / "Fig1/data/coverage_117.csv")
cols = [("LV mass", "lv_mass_harmonization"), ("HERMES2 HF", "hermes_harmonization"),
        ("FinnGen R12 HF", "finngen_harmonization")]
ax = Ax(sc, 1.05, by + 0.3, 2.3, 0.95, (0, 117), (0, 3))
seg = [("retained", BLUE, None, "FFFFFF"), ("outcome_position_missing", LIGHT, None, INK),
       ("palindrome_frequency_ambiguous", "FFFFFF", "outline", INK)]
bar_h = 0.2
for i, (lab, col) in enumerate(cols):
    yc = ax.y0 + (i + 0.5) * ax.h / 3
    vc = cov[col].value_counts()
    x = 0
    for key, fill, pat, tc in seg:
        n = int(vc.get(key, 0))
        if n == 0: continue
        d = dict(fill=fill, stroke=MID if pat else None, lw=0.4)
        sc.rect(ax.fx(x), yc - bar_h / 2, ax.fx(x + n) - ax.fx(x), bar_h, **d)
        if key == "retained":
            sc.text(ax.fx(x) + 0.05, yc, str(n), size=TICK, color="FFFFFF", w=0.4)
        x += n
    rest = [int(vc.get(k, 0)) for k in ("outcome_position_missing", "palindrome_frequency_ambiguous")]
    sc.text(ax.fx(117) + 0.06, yc, f"{rest[0]} + {rest[1]}", size=TICK, w=0.6)
    sc.text(ax.x0 - 0.06, yc, lab, size=TICK, align="right", w=1.0)
ax.spines(left=False)
ax.xticks([0, 25, 50, 75, 100, 117], ["0", "25", "50", "75", "100", "117"])
ax.xlabel("Proteins in the primary set", dy=0.17)
sc.legend(0.1, by + 2.12, [("Estimable", dict(fill=BLUE)),
                            ("Outcome variant missing", dict(fill=LIGHT))], size=NOTE)
sc.legend(0.1, by + 2.32, [("Palindromic, unresolved", dict(fill="FFFFFF", stroke=MID))], size=NOTE)

# matrix of anchors and colocalized loci
mat = pd.read_csv(DATA / "Fig1/data/coverage_matrix.csv")
mx0, my0, cw, rh = 5.1, by + 0.55, 0.65, 0.15
for j, (lab, _) in enumerate(cols):
    sc.text(mx0 + (j + 0.5) * cw, my0 - 0.1, lab.replace(" HF", "\nHF").replace("FinnGen R12", "FinnGen\nR12") if j else lab, size=NOTE, align="center",
            valign="bottom", w=cw + 0.1, h=0.4, color=DARK)
row = 0
groups = [("Anchors", mat[mat["class"] == "Anchor"]), ("PP.H4\n> 0.8", mat[mat["class"] != "Anchor"])]
for gi, (gname, g) in enumerate(groups):
    if gi: row += 0.45
    gy0 = my0 + row * rh
    for _, r in g.iterrows():
        yc = my0 + (row + 0.5) * rh
        sc.text(mx0 - 0.06, yc, r["gene"], size=TICK, align="right", w=0.6, italic=False)
        for j, (lab, _) in enumerate(cols):
            v, xc = r[lab], mx0 + (j + 0.5) * cw
            if v == "retained":
                sc.marker(xc, yc, "o", s=0.075, fill=BLUE)
            elif v == "no_eligible_instrument":
                sc.line(xc - 0.03, yc, xc + 0.03, yc, stroke=MID, lw=0.9)
            else:
                sc.marker(xc, yc, "o", s=0.075, fill="FFFFFF", stroke=BLUE, lw=0.7)
        row += 1
    gy1 = my0 + row * rh
    sc.line(mx0 - 0.62, gy0 + 0.02, mx0 - 0.62, gy1 - 0.02, stroke=MID, lw=0.5)
    sc.text(mx0 - 0.68, (gy0 + gy1) / 2, gname, size=NOTE, color=DARK, align="right", w=0.75)
sc.legend(4.3, by + 2.12, [("Estimable", dict(kind="o", fill=BLUE, s=0.065)),
                            ("Lead missing", dict(kind="o", fill="FFFFFF", stroke=BLUE, s=0.065))], size=NOTE)
sc.legend(4.3, by + 2.32, [("No eligible instrument", dict(kind="line", stroke=MID))], size=NOTE)
sc.save(HERE / "build/fig1.json")
