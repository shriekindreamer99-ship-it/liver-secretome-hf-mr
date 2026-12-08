// Render scene JSON files (written by figN.py) into one native, editable PPTX.
// Every mark is a native PowerPoint shape or text box: no pictures.
// Usage: node render_scene.mjs out.pptx scene1.json [scene2.json ...]
import fs from "node:fs";
import PptxGenJS from "pptxgenjs";

const [out, ...scenes] = process.argv.slice(2);
if (!out || !scenes.length) throw new Error("usage: node render_scene.mjs out.pptx scene.json ...");

const FONT = "Arial";
const pptx = new PptxGenJS();
const first = JSON.parse(fs.readFileSync(scenes[0], "utf8"));
pptx.defineLayout({ name: "FIG", width: first.width, height: first.height });
pptx.layout = "FIG";
pptx.title = "Figures";
pptx.theme = { headFontFace: FONT, bodyFontFace: FONT };

const lineOpt = (s) => s.stroke
  ? { color: s.stroke, width: s.lw ?? 0.5, dashType: s.dash ?? "solid" }
  : { type: "none" };
const fillOpt = (s) => s.fill
  ? { color: s.fill, transparency: s.alpha != null ? Math.round((1 - s.alpha) * 100) : 0 }
  : { type: "none" };

function textBox(slide, s) {
  // anchor point (x, y); box extends according to align/valign
  const w = s.w ?? 3, h = s.h ?? (s.size / 72) * 1.6;
  let x = s.x, y = s.y;
  if (!s.box) {
    if ((s.align ?? "left") === "center") x -= w / 2;
    else if (s.align === "right") x -= w;
    if ((s.valign ?? "middle") === "middle") y -= h / 2;
    else if (s.valign === "bottom") y -= h;
  }
  const body = s.runs
    ? s.runs.map((r) => ({ text: r.text, options: { bold: r.bold, italic: r.italic, color: r.color ?? s.color ?? "222222",
        superscript: r.sup, subscript: r.sub, breakLine: r.br, fontSize: r.size ?? s.size } }))
    : s.text;
  slide.addText(body, {
    x, y, w, h, fontFace: FONT, fontSize: s.size, bold: !!s.bold, italic: !!s.italic,
    color: s.color ?? "222222", align: s.align ?? "left", valign: s.valign ?? "middle",
    margin: 0, rotate: s.rot ?? 0, fit: "none", objectName: s.name,
    fill: s.fill ? { color: s.fill } : undefined, lineSpacingMultiple: s.lsm ?? 1.0,
    paraSpaceBefore: 0, paraSpaceAfter: 0,
  });
}

for (const file of scenes) {
  const scene = JSON.parse(fs.readFileSync(file, "utf8"));
  const slide = pptx.addSlide();
  slide.background = { color: "FFFFFF" };
  for (const s of scene.items) {
    const name = s.name;
    switch (s.t) {
      case "rect": case "ellipse": case "diamond": case "triangle": case "roundRect": case "rightArrow": case "downArrow": {
        const shape = { rect: "rect", ellipse: "ellipse", diamond: "diamond", triangle: "triangle", roundRect: "roundRect", rightArrow: "rightArrow", downArrow: "downArrow" }[s.t];
        const opt = { x: s.x, y: s.y, w: Math.max(s.w, 0.002), h: Math.max(s.h, 0.002),
          fill: fillOpt(s), line: lineOpt(s), objectName: name, rotate: s.rot ?? 0, flipV: !!s.flipV };
        if (s.t === "roundRect") opt.rectRadius = s.radius ?? 0.04;
        if (s.pattern) opt.fill = { type: "pattern", pattern: s.pattern, color: s.patternColor ?? "9A9A9A", bgColor: s.fill ?? "FFFFFF" };
        if (s.text != null) {
          slide.addText(s.text, { ...opt, shape, fontFace: FONT, fontSize: s.size ?? 7, bold: !!s.bold,
            color: s.color ?? "222222", align: s.align ?? "center", valign: "middle", margin: s.margin ?? 2 });
        } else slide.addShape(shape, opt);
        break;
      }
      case "line": {
        const x = Math.min(s.x1, s.x2), y = Math.min(s.y1, s.y2);
        slide.addShape("line", { x, y, w: Math.abs(s.x2 - s.x1), h: Math.abs(s.y2 - s.y1),
          flipH: s.x2 < s.x1, flipV: s.y2 < s.y1, objectName: name,
          line: { color: s.stroke ?? "222222", width: s.lw ?? 0.5, dashType: s.dash ?? "solid",
            beginArrowType: s.arrowStart ?? "none", endArrowType: s.arrowEnd ?? "none" } });
        break;
      }
      case "path": {
        const xs = s.pts.map((p) => p[0]), ys = s.pts.map((p) => p[1]);
        const x = Math.min(...xs), y = Math.min(...ys);
        const w = Math.max(Math.max(...xs) - x, 0.001), h = Math.max(Math.max(...ys) - y, 0.001);
        const pts = s.pts.map((p) => ({ x: p[0] - x, y: p[1] - y }));
        if (s.closed) pts.push({ close: true });
        slide.addShape("custGeom", { x, y, w, h, points: pts, objectName: name,
          line: lineOpt(s), fill: s.closed ? fillOpt(s) : { type: "none" } });
        break;
      }
      case "text": textBox(slide, s); break;
      default: throw new Error(`unknown item ${s.t}`);
    }
  }
}
await pptx.writeFile({ fileName: out, compression: true });
console.log(JSON.stringify({ output: out, slides: scenes.length }));
