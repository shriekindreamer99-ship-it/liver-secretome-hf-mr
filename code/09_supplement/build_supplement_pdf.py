from pathlib import Path
from io import BytesIO
from reportlab.pdfgen.canvas import Canvas
from xml.sax.saxutils import escape, quoteattr
import re
import sys
import json

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import BaseDocTemplate, Flowable, Frame, KeepTogether, LongTable, PageBreak, PageTemplate, Paragraph, Spacer, TableStyle
from reportlab.platypus.tableofcontents import TableOfContents

import os
ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "results/supplemental"
ART = Path(os.environ.get("LIVER_MR_SUPP_ART", ROOT / "figures/supp_v1/published"))
TITLE = "Liver-Enriched Secreted Proteins and Heart Failure: Comparing Observational Associations With Mendelian Randomization Estimates"
PAGE_WIDTH, PAGE_HEIGHT = letter
MARGIN = 50
TEXT_WIDTH = PAGE_WIDTH - 2 * MARGIN
INK = BODY = colors.black
FONT_DIR = Path(os.environ.get("LIVER_MR_FONT_DIR", "/System/Library/Fonts/Supplemental"))
for name, basename in {
    "TimesText": "Times New Roman.ttf",
    "TimesBold": "Times New Roman Bold.ttf",
    "TimesItalic": "Times New Roman Italic.ttf",
    "TimesBoldItalic": "Times New Roman Bold Italic.ttf",
}.items():
    pdfmetrics.registerFont(TTFont(name, str(FONT_DIR / basename)))
pdfmetrics.registerFontFamily("TimesText", normal="TimesText", bold="TimesBold", italic="TimesItalic", boldItalic="TimesBoldItalic")

def style(name, **props):
    settings = dict(fontName="TimesText", fontSize=11, leading=14, textColor=BODY,
                    spaceBefore=0, spaceAfter=7)
    settings.update(props)
    return ParagraphStyle(name, **settings)

STYLES = {
    "title": style("title", fontName="TimesBold", fontSize=20, leading=23, spaceAfter=9),
    "subtitle": style("subtitle", spaceAfter=16),
    "section": style("section", fontName="TimesBold", fontSize=15, leading=18, spaceAfter=10, keepWithNext=True),
    "toc_section": style("toc_section", fontName="TimesBold", leading=13, spaceBefore=4, spaceAfter=0),
    "toc_entry": style("toc_entry", leading=12.6, spaceAfter=0, leftIndent=14),
    "heading": style("heading", fontName="TimesBold", fontSize=12, leading=15, spaceBefore=6, spaceAfter=5, keepWithNext=True),
    "table_heading": style("table_heading", fontName="TimesBold", fontSize=11, leading=14, spaceAfter=8, keepWithNext=True),
    "body": style("body"),
    "note": style("note", fontSize=9, leading=11.5, spaceAfter=6),
    "col": style("col", fontName="TimesBold", fontSize=9, leading=11.4, spaceAfter=0, splitLongWords=False),
    "colnum": style("colnum", fontName="TimesBold", fontSize=9, leading=11.4, spaceAfter=0, alignment=TA_RIGHT),
    "cell": style("cell", fontSize=9, leading=11.4, spaceAfter=0),
    "cellnum": style("cellnum", fontSize=9, leading=11.4, spaceAfter=0, alignment=TA_RIGHT),
    "caption": style("caption"),
    "figuretitle": style("figuretitle", fontName="TimesBold", spaceAfter=10, keepWithNext=True),
    "appendix_row": style("appendix_row", spaceAfter=6, leftIndent=55, firstLineIndent=-55),
}
LINK = re.compile(r"\[([^\]]+)\]\((<[^>]+>|[^)]+)\)")
SUPERS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻ᵀ", "0123456789−T")
SUBS = str.maketrans("₀₁₂₃₄₅₆₇₈₉ᵧ", "0123456789y")
DASHES = str.maketrans({"‑": "-"})
def typography(text):
    text = escape(text.translate(DASHES))
    text = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁻ᵀ]+", lambda m: "<sup>" + m[0].translate(SUPERS) + "</sup>", text)
    text = re.sub(r"[₀₁₂₃₄₅₆₇₈₉ᵧ]+", lambda m: "<sub>" + m[0].translate(SUBS) + "</sub>", text)
    return text

def emphasis(source):
    out = typography(source)
    out = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", out)
    out = re.sub(r"(?<!\*)\*(?!\*)([^*]+)\*(?!\*)", r"<i>\1</i>", out)
    out = re.sub(r"\x60([^\x60]+)\x60", r"\1", out)
    return out

def inline(source):
    parts = []
    prev = 0
    for match in LINK.finditer(source):
        parts.append(emphasis(source[prev:match.start()]))
        label, target = match[1], match[2].strip("<>")
        view = emphasis(label)
        if target.startswith(("https://", "http://")):
            color = "#000000"
            parts.append(f"<a href={quoteattr(target)} color='{color}'>{view}</a>")
        else:
            # Local paths are print citations, without links to a workstation filesystem.
            parts.append(view)
        prev = match.end()
    parts.append(emphasis(source[prev:]))
    return "".join(parts)

CROSSREF = re.compile(r"(?P<label>Tables?|Figures?|Supplemental Methods) S[0-9]+(?:[–-]S?[0-9]+|(?:, and |, | and )S[0-9]+)*")
REF_NUMBER = re.compile(r"\bS?([0-9]+)\b")

def crossrefs(markup):
    def link_group(group):
        group_type = group["label"]
        prefix = "method" if group_type == "Supplemental Methods" else ("figure" if group_type.startswith("Figure") else "table")
        def link_number(match):
            number = int(match[1])
            destination = f"data-{number}" if prefix == "table" and number >= 10 else f"{prefix}-{number}"
            return f'<a href="#{destination}">{match[0]}</a>'
        return REF_NUMBER.sub(link_number, group[0])
    return CROSSREF.sub(link_group, markup)

def para(text, format_name="body", *, links=True):
    markup = inline(text)
    return Paragraph(crossrefs(markup) if links else markup, STYLES[format_name])

def heading(title, level, key, format_name):
    p = para(title, format_name, links=False)
    p.toc = (level, title, key, True)
    return p

def sections(path):
    result = []
    for raw in re.split(r"\n(?=## )",path.read_text(encoding="utf-8")):
        if raw.startswith("## "):
            first, _, rest = raw.partition("\n")
            result.append((first[3:],rest.strip()))
    return result

def splitrow(source):
    return [s.replace(r"\|","|").strip() for s in re.split(r"(?<!\\)\|",source.strip()[1:-1])]

TABLE_WIDTHS = {
    1: ([70, 90, 83, 94, 60, 115], set()),
    2: ([38, 121, 101, 101, 151], set()),
    3: ([39, 111, 273, 89], set()),
    4: ([86, 138, 101, 187], set()),
    5: ([148, 52, 312], {1}),
    6: ([105, 116, 32, 53, 105, 47, 54], {2,3,4,5,6}),
    7: ([98, 40, 44.3, 64.5, 32.7, 15.8, 35.7, 81.9, 78.6, 20.5], set(range(2,10))),
    8: ([42, 211, 42, 217], {2}),
    9: ([54, 50, 80, 22, 76, 110, 54, 66], {3,6}),
}

def table(lines, table_id):
    values = [splitrow(line) for line in lines]
    weights, nums = TABLE_WIDTHS[table_id]
    if not all(len(row)==len(weights) for row in values):
        raise ValueError((table_id, [len(row) for row in values], len(weights)))
    headings = [para(v, "colnum" if c in nums else "col", links=False) for c,v in enumerate(values[0])]
    rows = [[para(v, "cellnum" if c in nums else "cell") for c,v in enumerate(row)]
            for row in values[2:]]
    col_widths = [TEXT_WIDTH * n / sum(weights) for n in weights]
    out = LongTable([headings,*rows],colWidths=col_widths,repeatRows=1,splitByRow=1,hAlign="LEFT")
    rules = [
        ("LINEABOVE",(0,0),(-1,0),0.8,INK),
        ("LINEBELOW",(0,0),(-1,0),0.55,INK),
        ("LINEBELOW",(0,-1),(-1,-1),0.8,INK),
        ("VALIGN",(0,0),(-1,-1),"TOP"),
        ("TOPPADDING",(0,0),(-1,0),6),
        ("BOTTOMPADDING",(0,0),(-1,0),6),
        ("TOPPADDING",(0,1),(-1,-1),3 if table_id in (3, 4, 5, 9) else 4),
        ("BOTTOMPADDING",(0,1),(-1,-1),3 if table_id in (3, 4, 5, 9) else 4),
        ("LEFTPADDING",(0,0),(-1,-1),4.5),
        ("RIGHTPADDING",(0,0),(-1,-1),4.5),
    ]
    out.setStyle(TableStyle(rules))
    return out

def blocks(text, table_id=None):
    out = []
    for block in re.split(r"\n\s*\n", text.strip()):
        lines = block.splitlines()
        if lines[0].startswith("|"):
            out.extend([table(lines, table_id), Spacer(1, 6)])
        else:
            out.append(para(" ".join(lines), "note" if table_id is not None else "body"))
    return out

CAPTIONS = [
    (
        "Genetically predicted liver fat and left ventricular mass",
        "**A,** MRI liver fat. **B,** FinnGen release 13 nonalcoholic fatty liver disease (NAFLD). "
        "Points and horizontal bars show estimates and 95% confidence intervals (CIs) from inverse-variance weighting (IVW), weighted median and MR-Egger. "
        "The number of harmonized instruments is shown as k. The outcome is in standard deviation (SD) units of inverse-normal-transformed left ventricular (LV) mass. "
        "Exposure units are one SD of inverse-normal-transformed MRI liver fat in panel A and one unit of log odds of NAFLD in panel B. "
        "Neither IVW result met the prespecified criterion. The MRI estimate was exploratory because UK Biobank imaging sample overlap could not be excluded. See Table S6 and Supplemental Methods S2."
    ),
    (
        "Genetic estimates for prespecified anchor proteins",
        "**A,** Left ventricular (LV) mass in standard deviation (SD) units. **B,** HERMES2 heart failure (HF) on the relative-risk (RR) scale. "
        "Both panels report effects per 1 SD of genetically predicted protein abundance. Squares show Wald estimates using the Stage 1 lead variant. "
        "Open diamonds show the generalized inverse-variance weighted sensitivity estimate for HP using instruments selected at r² < 0.1 after excluding rs217184. "
        "Horizontal lines are 95% confidence intervals. The CP and HAMP lead variants were absent from HERMES2, and HPX had no eligible instrument for either outcome. "
        "See Table S8 and Supplemental Data Tables S11, S12 and S15."
    ),
    (
        "Observational-genetic compatibility across sensitivity analyses",
        "**A,** Primary compatibility criterion. **B,** Strict criterion. Both panels use the same 89 paired proteins, displaying only those with the published Bonferroni-adjusted observational P < 0.05 in each model. "
        "Class A indicates that the observed magnitude was not supported, B is inconclusive and C is compatible in direction and magnitude. The pale orange segment in panel B shows primary class A assignments that did not meet the strict criterion. "
        "At right, n gives the number achieving the observational threshold, with the opposite-direction A′ subset of A in parentheses where present. "
        "No protein met the criterion for compatibility in both direction and magnitude in any model. The comparison is descriptive. See Table S7, Supplemental Methods S8 and Supplemental Data Tables S25 and S26."
    ),
]

author_caption = INPUTS / "figs1_author_caption.txt"
if author_caption.exists():
    title, caption = author_caption.read_text().strip().split("\n", maxsplit=1)
    CAPTIONS[0] = (title, caption)

s4_caption = Path(os.environ.get("LIVER_MR_FIG_S4_CAPTION", INPUTS / "figs4_author_caption.txt"))
s4_title, s4_body = s4_caption.read_text(encoding="utf-8").strip().split("\n", maxsplit=1)
CAPTIONS.append((s4_title, s4_body.strip()))

placement = {}
figure_sources = {i: PdfReader(ART / f"FigS{i}.pdf") for i in range(1, 4)}
external_figure = ART / "FigS4.pdf"
if external_figure.is_file():
    figure_sources[4] = PdfReader(external_figure)
else:
    placeholder = BytesIO()
    canvas = Canvas(placeholder, pagesize=(TEXT_WIDTH, 92))
    canvas.setFont("TimesText", 11)
    canvas.drawString(13, 66, "Figure S4 is generated locally from the Njoroge S8/S9 workbook.")
    canvas.drawString(13, 46, "See the repository README for the workbook, source-row locators,")
    canvas.drawString(13, 28, "and the commands to reproduce the figure.")
    canvas.save()
    placeholder.seek(0)
    figure_sources[4] = PdfReader(placeholder)
# The author-updated Fig. S2 PPTX and its matching vector QA export share the same labels.

for r in figure_sources.values():
    assert len(r.pages) == 1 and (r.pages[0].rotation or 0) == 0
class FigureSlot(Flowable):
    def __init__(self,num):
        Flowable.__init__(self)
        self.num = num
        media = figure_sources[num].pages[0].mediabox
        self.width = float(media.width)
        self.height = float(media.height)
        self.scale = min(1.0, TEXT_WIDTH/self.width)
    def wrap(self,av_width,av_height):
        return av_width,self.height*self.scale
    def drawOn(self,canv,x,y,_sW=0):
        placement[self.num] = (canv.getPageNumber(),x+(TEXT_WIDTH-self.width*self.scale)/2,y,self.scale)

def decorate(canv, doc):
    canv.setFillColor(INK)
    canv.setFont("TimesText", 11)
    canv.drawRightString(PAGE_WIDTH-MARGIN,30,str(doc.page))

class Supplement(BaseDocTemplate):
    def __init__(self,path):
        BaseDocTemplate.__init__(self,str(path),pagesize=letter,title="Supplemental Materials",author="",
            subject=TITLE,showBoundary=False,pageCompression=True)
        frame = Frame(MARGIN,59,TEXT_WIDTH,PAGE_HEIGHT-112,leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)
        self.addPageTemplates(PageTemplate("document",[frame],onPage=decorate))
    def afterFlowable(self,item):
        if hasattr(item,"toc"):
            level, title, key, in_contents = item.toc
            self.canv.bookmarkPage(key, fit="FitH", top=min(PAGE_HEIGHT-40, self.frame._y + item.height + 5))
            self.canv.addOutlineEntry(title, key, level, closed=False)
            if in_contents:
                self.notify("TOCEntry", (level, inline(title), self.page, key))

story = [
    Spacer(1,8),
    para("Supplemental Materials","title"),
    para(TITLE,"subtitle"),
    para("Contents","heading"),
]
toc = TableOfContents()
toc.levelStyles = [STYLES["toc_section"],STYLES["toc_entry"]]
toc.dotsMinLevel=1
story.extend([toc,PageBreak(),heading("Supplemental Methods",0,"methods","section")])

for i,(title,body) in enumerate(sections(INPUTS / "supplemental_methods.md"),1):
    story.append(heading(title,1,f"method-{i}","heading"))
    if i == 8:
        normal, separator, external = body.partition("\n\nExternal observational cohort check (post hoc).")
        assert separator
        story.extend(blocks(normal))
        story.append(KeepTogether(blocks("External observational cohort check (post hoc)."+external)))
    else:
        story.extend(blocks(body))
for i, (caption_title, caption) in enumerate(CAPTIONS, 1):
    story.append(PageBreak())
    if i == 1:
        story.append(heading("Supplemental Figures", 0, "figures", "section"))
    title = f"Figure S{i}. {caption_title}"
    story.append(heading(title, 1, f"figure-{i}", "figuretitle"))
    story.append(KeepTogether([FigureSlot(i), Spacer(1, 13), para(caption, "caption")]))

for i, (title, body) in enumerate(sections(INPUTS/"supplemental_tables.md"), 1):
    if i in (1, 2, 3, 4, 9):
        story.append(PageBreak())
    if i == 1:
        story.append(heading("Supplemental Tables", 0, "tables", "section"))
    table_story = [heading(title, 1, f"table-{i}", "table_heading"), *blocks(body, i)]
    if 4 <= i <= 8:
        story.append(KeepTogether([*table_story, Spacer(1, 11)]))
    else:
        story.extend(table_story)

story.extend([PageBreak(), heading("Supplemental Data Workbook", 0, "data-workbook", "section"),
              para("Tables S10–S27 are provided in Supplemental Data.xlsx. The Dictionary includes field definitions and source files for the PDF tables and for Table S27.")])
for number, title in json.loads((INPUTS/"workbook_titles.json").read_text()).items():
    item = para(f"**Table S{number}.**   {title}", "appendix_row", links=False)
    item.toc = (1, f"Table S{number}. {title}", f"data-{number}", False)
    story.append(item)

from tempfile import TemporaryDirectory
working = TemporaryDirectory()
base = Path(working.name) / "layout.pdf"
doc = Supplement(base)
doc.multiBuild(story, maxPasses=6)
assert sorted(placement) == [1, 2, 3, 4]
writer = PdfWriter(clone_from=base)
for i,(page_no,x,y,scale) in sorted(placement.items()):
    src = figure_sources[i].pages[0]
    box = src.mediabox
    transform = Transformation().translate(-float(box.left),-float(box.bottom)).scale(scale).translate(x,y)
    writer.pages[page_no-1].merge_transformed_page(src,transform,over=True)
writer.add_metadata({"/Title": "Supplemental Materials", "/Subject": TITLE})
output = Path(sys.argv[1])
with output.open("wb") as f:
    writer.write(f)
print("Figures on pages",[(i,layout[0]) for i,layout in sorted(placement.items())])
print("Total pages",len(writer.pages))

