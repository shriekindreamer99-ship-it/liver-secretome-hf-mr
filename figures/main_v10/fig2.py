"""Fig. 2 | Theoretical detectability and observed precision across 117 proteins."""
import pandas as pd
from figlib import *

sc = Scene(height=4.25)
cdf = pd.read_csv(DATA / "Fig2/data/mde_cdf.csv")
ci = pd.read_csv(DATA / "Fig2/data/ci_scenarios.csv")

specs = [
    ("a", "LV mass · minimum detectable effect", "LV mass", (0.01, 0.6),
     [0.01, 0.02, 0.05, 0.1, 0.2, 0.5], ["0.01", "0.02", "0.05", "0.1", "0.2", "0.5"],
     "MDE (SD of LV mass per SD of protein)", [0.05, 0.1, 0.2]),
    ("b", "HERMES2 HF · minimum detectable effect", "HERMES2 HF", (0.009, 0.5),
     [0.01, 0.02, 0.05, 0.1, 0.2, 0.5], ["1.01", "1.02", "1.05", "1.10", "1.20", "1.50"],
     "MDE (RR per SD of protein)", [0.05, 0.1, 0.2]),
]
for k, (L, title, oc, xlim, xt, xtl, xl, bounds) in enumerate(specs):
    x0 = 0.55 + k * 3.5
    sc.letter(x0 - 0.55, 0.02, L, title)
    ax = Ax(sc, x0, 0.4, 2.85, 1.35, xlim, (0, 1), xlog=True)
    d = cdf[cdf.outcome == oc].sort_values("rank")
    nu, n = int(d.n_untestable.iloc[0]), int(d.n_total.iloc[0])
    top = 1 - nu / n
    # untestable band
    sc.rect(ax.x0, ax.fy(1), ax.w, ax.fy(top) - ax.fy(1), fill=PALE)
    sc.text(ax.x0 + 0.05, (ax.fy(1) + ax.fy(top)) / 2, f"{nu} untestable ({nu / n:.0%})", size=NOTE, color=DARK,
            w=1.2)
    for v in [0.25, 0.5, 0.75]:
        ax.hline(v, stroke=PALE, lw=0.4)
    blab = ["0.05", "0.10", "0.20"] if oc == "LV mass" else ["1.05", "1.10", "1.20"]
    for b, bl in zip(bounds, blab):
        ax.vline(b, stroke=MID, lw=0.5, dash="sysDot")
        share = (d.plot_value <= b + 1e-12).sum() / n
        sc.marker(ax.fx(b), ax.fy(share), "o", s=0.07, fill=BLUE, stroke="FFFFFF", lw=0.5)
        sc.text(ax.fx(b) + 0.05, ax.fy(share) + 0.09, f"{share:.0%}", size=NOTE, color=BLUE, bold=True, w=0.4)
    # step curve
    pts = [(ax.fx(xlim[0]), ax.fy(0))]
    prev = 0
    for _, r in d.iterrows():
        x = ax.fx(max(min(r.plot_value, xlim[1]), xlim[0]))
        pts += [(x, ax.fy(prev)), (x, ax.fy(r.cdf_all))]
        prev = r.cdf_all
    pts.append((ax.fx(xlim[1]), ax.fy(prev)))
    sc.path(pts, stroke=INK, lw=1.0)
    ax.spines()
    ax.xticks(xt, xtl)
    ax.yticks([0, 0.25, 0.5, 0.75, 1], ["0", "25", "50", "75", "100"])
    ax.xlabel(xl, dy=0.17, size=TICK)
    ax.ylabel("Cumulative % of 117 proteins", dx=0.33, size=TICK)

# ---------------- c, d  observed precision ---------------------------------
rows = {
    "LV mass": ["±0.05 SD", "±0.10 SD", "±0.20 SD"],
    "HERMES2 HF": ["RR 0.952–1.05", "RR 0.909–1.10", "RR 0.833–1.20"],
}
segs = [("all_ci_inside", BLUE, "FFFFFF"), ("all_ci_over", BLUE_L, INK), ("untestable", PALE, DARK)]
for k, (L, oc, title) in enumerate([("c", "LV mass", "LV mass · observed 95% CI precision"),
                                    ("d", "HERMES2 HF", "HERMES2 HF · observed 95% CI precision")]):
    x0 = 0.95 + k * 3.5
    y0 = 2.55
    sc.letter(x0 - 0.95, y0 - 0.2, L, title)
    ax = Ax(sc, x0, y0 + 0.14, 2.45, 0.95, (0, 117), (0, 3))
    d = ci[ci.outcome == oc].sort_values("scenario_percent")
    for i, (_, r) in enumerate(d.iterrows()):
        yc = ax.y0 + (i + 0.5) * ax.h / 3
        x, bh = 0, 0.2
        for key, fill, tc in segs:
            v = int(r[key])
            sc.rect(ax.fx(x), yc - bh / 2, ax.fx(x + v) - ax.fx(x), bh, fill=fill)
            sc.text(ax.fx(x + v / 2), yc, str(v), size=TICK, color=tc, align="center", w=0.3)
            x += v
        assert x == 117, (oc, r.scenario_percent, x)
        sc.text(ax.x0 - 0.06, yc, rows[oc][i], size=TICK, align="right", w=0.9)
    ax.spines(left=False)
    ax.xticks([0, 29.25, 58.5, 87.75, 117], ["0", "25", "50", "75", "100"])
    ax.xlabel("% of 117 proteins", dy=0.17, size=TICK)

sc.legend(1.3, 4.1, [("95% CI entirely within bounds", dict(fill=BLUE)),
                      ("95% CI extends beyond bounds", dict(fill=BLUE_L)),
                      ("Untestable", dict(fill=PALE))], size=NOTE, gap=0.3)
sc.text(0.0, 1.95, "", size=NOTE)
sc.save(HERE / "build/fig2.json")
