"""Fig. S3 | Observational-genetic compatibility classes across observational models (counts)."""
import pandas as pd
from figlib import *

d = pd.read_csv(DATA / "FigS3_observational_sensitivity.csv").set_index("observation_model")
models = [("fixed", "ARIC + HUNT, fixed effect (primary)"), ("random", "ARIC + HUNT, random effects"),
          ("aric_v3", "ARIC visit 3"), ("aric_v5", "ARIC visit 5"), ("hunt3", "HUNT3 only")]
A_COL, A2_COL, B_COL, C_COL = TERRA, "F2C7A6", BLUE_L, "FFFFFF"   # as in main Fig 3
RH = 0.25
PH = len(models) * RH + 0.66
sc = Scene(height=0.05 + 2 * PH + 0.42)
XL, X0, W = 0.0, 2.45, 3.6
for k, (L, cl) in enumerate([("a", "main"), ("b", "strict_A")]):
    y0 = 0.02 + k * PH
    sc.letter(0, y0, L)
    sc.text(0.2, y0 + 0.08, "Primary criterion" if cl == "main" else "Strict criterion", size=LABEL, bold=True, w=2)
    sc.text(X0 + W + 0.12, y0 + 0.08, "n (A′ within A)", size=TICK, bold=True, w=1.2)
    top = y0 + 0.26
    ax = Ax(sc, X0, top, W, len(models) * RH, (0, 25), (0, len(models)))
    for i, (mk, ml) in enumerate(models):
        r = d.loc[mk]; n = int(r.n)
        yc = top + (i + 0.5) * RH
        sc.text(0.2, yc, ml, size=TICK, w=2.2, bold=(mk == "fixed"))
        if cl == "main":
            segs = [(r.main_A, A_COL, INK), (r.main_B, B_COL, INK)]
        else:
            segs = [(r.strict_A_A, A_COL, INK), (r.strict_A_strict_A_threshold_unmet, A2_COL, INK), (r.strict_A_B, B_COL, INK)]
        x, bh = 0, 0.17
        for v, fill, tc in segs:
            v = int(v)
            if v == 0: continue
            sc.rect(ax.fx(x), yc - bh / 2, ax.fx(x + v) - ax.fx(x), bh, fill=fill)
            if v * W / 25 > 0.12:
                sc.text(ax.fx(x + v / 2), yc, str(v), size=TICK, color=tc, align="center", w=0.3)
            x += v
        assert x == n and int(r.main_C) == 0 and int(r.strict_A_C) == 0, (mk, cl, x, n)
        ap = int(r.main_A_prime_subset)
        sc.text(X0 + W + 0.12, yc, f"{n}" + (f" ({ap})" if ap else ""), size=TICK, w=1.0)
    ax.spines(left=False)
    ax.xticks([0, 5, 10, 15, 20, 25])
    ax.xlabel("Observationally associated proteins, n", dy=0.17, size=TICK)
ly = sc.h - 0.2
legend = [
    (0.20, A_COL, "A Observed magnitude not supported"),
    (2.31, A2_COL, "A, primary only; strict not met"),
    (4.05, B_COL, "B Inconclusive"),
    (5.19, C_COL, "C Compatible in direction and"),
]
for x, color, label in legend:
    sc.rect(x, ly - 0.044, 0.11, 0.088, fill=color, stroke=INK if color == C_COL else None)
    sc.text(x + 0.16, ly - (0.0625 if color == C_COL else 0), label, size=NOTE, w=1.90 if color == A_COL else 1.61)
sc.text(5.35, ly + 0.0625, "magnitude (0 in every model)", size=NOTE, w=1.7)
sc.save(HERE / "build/figS3.json")
