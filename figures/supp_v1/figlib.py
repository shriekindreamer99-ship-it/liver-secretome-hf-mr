"""Shared helpers: build a figure as a list of native-shape primitives (inches),
saved as scene JSON and rendered to editable PPTX by render_scene.mjs."""
import json, math
from pathlib import Path

HERE = Path(__file__).resolve().parent
import os
DATA = Path(os.environ.get("LIVER_MR_SUPP_FIGURE_DATA", HERE.parents[1] / "results/figure_source/supp"))

# ---- palette: grey base + three semantic colours -------------------------
INK = "000000"      # text, key marks
DARK = "000000"     # secondary text
MID = "8A949A"      # neutral marks
LIGHT = "C9D0D4"    # light neutral
PALE = "E8EAED"     # background, missing, untestable
FAINT = "F4F5F6"
BLUE = "247DB8"     # core evidence: shared signal / estimable / key result (bright azure)
BLUE_L = "9AC5E0"   # light tint of the core colour
TERRA = "DC925E"    # distinct signals (H3), bright apricot
PURPLE = "8E3BB8"   # index / missense variant (LocusZoom convention)
RED = PURPLE
HCOL = {"H0": "EEF0F2", "H1": "CFD8DE", "H2": "A9B5BC", "H3": TERRA, "H4": BLUE}

# ---- type scale (pt) -------------------------------------------------------
LETTER, TITLE, LABEL, TICK, NOTE = 10, 8, 8, 8, 8

FIG_W = 7.087  # 180 mm double column


class Scene:
    def __init__(self, height, width=FIG_W):
        self.w, self.h, self.items = width, height, []

    def add(self, **kw):
        self.items.append(kw)
        return kw

    # primitives
    def rect(self, x, y, w, h, fill=None, stroke=None, lw=0.5, **kw):
        return self.add(t="rect", x=x, y=y, w=w, h=h, fill=fill, stroke=stroke, lw=lw, **kw)

    def box(self, x, y, w, h, text, fill=FAINT, stroke=None, size=LABEL, bold=False, color=INK, t="rect", **kw):
        return self.add(t=t, x=x, y=y, w=w, h=h, fill=fill, stroke=stroke, lw=kw.pop("lw", 0.5), text=text,
                        size=size, bold=bold, color=color, **kw)

    def line(self, x1, y1, x2, y2, stroke=INK, lw=0.5, dash=None, arrow=False, **kw):
        d = dict(t="line", x1=x1, y1=y1, x2=x2, y2=y2, stroke=stroke, lw=lw)
        if dash: d["dash"] = dash
        if arrow: d["arrowEnd"] = "triangle"
        d.update(kw)
        return self.add(**d)

    def path(self, pts, stroke=INK, lw=0.75, dash=None, **kw):
        d = dict(t="path", pts=[[round(a, 4), round(b, 4)] for a, b in pts], stroke=stroke, lw=lw)
        if dash: d["dash"] = dash
        d.update(kw)
        return self.add(**d)

    def text(self, x, y, s, size=TICK, align="left", valign="middle", color=INK, bold=False, italic=False,
             rot=0, w=None, h=None, **kw):
        d = dict(t="text", x=x, y=y, text=s, size=size, align=align, valign=valign, color=color,
                 bold=bold, italic=italic, rot=rot)
        if w is not None: d["w"] = w
        if h is not None: d["h"] = h
        d.update(kw)
        return self.add(**d)

    def runs(self, x, y, runs, size=TICK, align="left", valign="middle", w=None, **kw):
        d = dict(t="text", x=x, y=y, runs=runs, size=size, align=align, valign=valign)
        if w is not None: d["w"] = w
        d.update(kw)
        return self.add(**d)

    def marker(self, x, y, kind="o", s=0.05, fill=INK, stroke=None, lw=0.4, **kw):
        t = {"o": "ellipse", "s": "rect", "d": "diamond", "^": "triangle"}[kind]
        return self.add(t=t, x=x - s / 2, y=y - s / 2, w=s, h=s, fill=fill, stroke=stroke, lw=lw, **kw)

    def letter(self, x, y, L, title=None):
        # AHA figure guidelines: uppercase panel letters >= 10 pt, no in-figure headings
        # (panel titles move to the figure legend; the title argument is kept only as documentation)
        self.text(x, y, L.upper(), size=LETTER, bold=True, valign="top", h=0.18)

    def legend(self, x, y, entries, gap=0.14, sw=0.11, size=TICK):
        """entries: list of (label, dict(fill=, stroke=, kind='rect'|'o'|'line', pattern=))"""
        cx = x
        for label, st in entries:
            kind = st.get("kind", "rect")
            if kind == "rect":
                d = dict(fill=st.get("fill"), stroke=st.get("stroke"), lw=0.4)
                if st.get("pattern"): d.update(pattern=st["pattern"], patternColor=st.get("patternColor", MID))
                self.rect(cx, y - sw * 0.4, sw, sw * 0.8, **d)
                cx += sw + 0.05
            elif kind == "line":
                self.line(cx, y, cx + 0.2, y, stroke=st.get("stroke", INK), lw=st.get("lw", 0.75), dash=st.get("dash"))
                if st.get("marker"):
                    self.marker(cx + 0.1, y, st["marker"], s=0.05, fill=st.get("mfill", st.get("stroke", INK)),
                                stroke=st.get("stroke"))
                cx += 0.25
            else:
                self.marker(cx + 0.03, y, kind, s=st.get("s", 0.06), fill=st.get("fill"), stroke=st.get("stroke"))
                cx += 0.1
            tw = text_w(label, size)
            self.text(cx, y, label, size=size, color=DARK, w=tw + 0.1)
            cx += tw + gap
        return cx

    def save(self, path):
        Path(path).write_text(json.dumps({"width": self.w, "height": self.h, "items": self.items}, ensure_ascii=False))


def text_w(s, size):
    """rough Arial width in inches"""
    narrow = set("ilI.,:;|!'()[]1 ")
    wide = set("MWmw@%")
    u = 0
    for c in str(s):
        u += 0.3 if c in narrow else 0.85 if c in wide else 0.72 if c.isupper() else 0.55
    return u * size / 72


class Ax:
    """Data-to-inch mapping for a plotting area (x0, y0 = top-left, inches)."""
    def __init__(self, sc, x0, y0, w, h, xlim, ylim, xlog=False, ylog=False):
        self.sc, self.x0, self.y0, self.w, self.h = sc, x0, y0, w, h
        self.xlim, self.ylim, self.xlog, self.ylog = xlim, ylim, xlog, ylog

    def _n(self, v, lim, log):
        a, b = lim
        if log: v, a, b = math.log10(v), math.log10(a), math.log10(b)
        return (v - a) / (b - a)

    def fx(self, v): return self.x0 + self._n(v, self.xlim, self.xlog) * self.w
    def fy(self, v): return self.y0 + self.h - self._n(v, self.ylim, self.ylog) * self.h

    def spines(self, left=True, bottom=True, lw=0.5):
        if left: self.sc.line(self.x0, self.y0, self.x0, self.y0 + self.h, lw=lw)
        if bottom: self.sc.line(self.x0, self.y0 + self.h, self.x0 + self.w, self.y0 + self.h, lw=lw)

    def xticks(self, vals, labels=None, size=TICK, tick=0.035, y=None):
        yb = self.y0 + self.h if y is None else y
        for i, v in enumerate(vals):
            x = self.fx(v)
            self.sc.line(x, yb, x, yb + tick, lw=0.5)
            lab = labels[i] if labels else fmt(v)
            self.sc.text(x, yb + tick + 0.02, lab, size=size, align="center", valign="top", w=0.6, h=size / 72 * 1.3)

    def yticks(self, vals, labels=None, size=TICK, tick=0.035):
        for i, v in enumerate(vals):
            y = self.fy(v)
            self.sc.line(self.x0 - tick, y, self.x0, y, lw=0.5)
            lab = labels[i] if labels else fmt(v)
            self.sc.text(self.x0 - tick - 0.03, y, lab, size=size, align="right", w=0.8)

    def xlabel(self, s, dy=0.2, size=LABEL):
        self.sc.text(self.x0 + self.w / 2, self.y0 + self.h + dy, s, size=size, align="center", valign="top",
                     w=self.w + 1, h=size / 72 * 1.4)

    def ylabel(self, s, dx=0.32, size=LABEL):
        cx, cy, w = self.x0 - dx, self.y0 + self.h / 2, self.h + 0.6
        h = size / 72 * 1.4
        self.sc.text(cx - w / 2, cy - h / 2, s, size=size, align="center", valign="middle", rot=270, w=w, h=h, box=True)

    def hline(self, v, **kw): self.sc.line(self.x0, self.fy(v), self.x0 + self.w, self.fy(v), **kw)
    def vline(self, v, **kw): self.sc.line(self.fx(v), self.y0, self.fx(v), self.y0 + self.h, **kw)


def fmt(v):
    if isinstance(v, str): return v
    if v == 0: return "0"
    if abs(v) < 0.1 and v != round(v, 2): return f"{v:g}"
    s = f"{v:g}"
    return s.replace("-", "−")


def minus(s):
    return str(s).replace("-", "−")
