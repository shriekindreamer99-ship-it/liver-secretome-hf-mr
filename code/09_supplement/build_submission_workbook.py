import os
#!/usr/bin/env python3
"""Export the supplemental workbook in the submission format.

Pass the assembled workbook and the output path. This final generation step
updates presentation and text labels. It preserves calculation inputs, numeric
precision, number formats, and the original worksheet structure.
"""

from argparse import ArgumentParser
from collections import Counter
from copy import deepcopy
from functools import lru_cache
from math import ceil
from os.path import relpath
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from urllib.parse import quote
from zipfile import ZipFile

from lxml import etree
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

from submission_labels import (
    HAN, INTERNAL, PROJECT_PATH, label_replacer, path_label, read_author_labels, remaining_internal,
)


SPREADSHEET = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
DRAWING = "http://schemas.openxmlformats.org/drawingml/2006/main"
RELATIONSHIPS = "http://schemas.openxmlformats.org/package/2006/relationships"
OFFICE_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
FONT = "Times New Roman"
BLACK = "FF000000"
SHEET_PART = re.compile(r"xl/worksheets/sheet[0-9]+\.xml")
GUTTER = re.compile(r"A[0-9]+")


def tag(name):
    return f"{{{SPREADSHEET}}}{name}"


def xml_bytes(root):
    return etree.tostring(root, encoding="UTF-8", xml_declaration=True, standalone=True)


def cell_text(cell, strings):
    value = cell.findtext(tag("v"))
    if cell.get("t") == "s":
        return strings[int(value)]
    if cell.get("t") == "inlineStr":
        return "".join(cell.find(tag("is")).itertext())
    return value


def node(parent, name, before=()):
    result = parent.find(tag(name))
    if result is None:
        result = etree.Element(tag(name))
        for existing in parent:
            if existing.tag in {tag(item) for item in before}:
                parent.insert(parent.index(existing), result)
                break
        else:
            parent.append(result)
    return result


def style_font(font, size):
    color = node(font, "color", before=("sz", "name", "family", "charset", "scheme"))
    color.attrib.clear()
    color.set("rgb", BLACK)
    node(font, "sz", before=("name", "family", "charset", "scheme")).set("val", str(size))
    node(font, "name", before=("family", "charset", "scheme")).set("val", FONT)
    scheme = font.find(tag("scheme"))
    if scheme is not None:
        font.remove(scheme)


def border_side(border, edge):
    side = node(border, edge)
    side.set("style", "thin")
    color = node(side, "color")
    color.attrib.clear()
    color.set("rgb", BLACK)


def style_workbook(root, title_styles):
    fonts = root.find(tag("fonts"))
    borders = root.find(tag("borders"))
    cell_formats = root.find(tag("cellXfs"))
    title_fonts = {int(cell_formats[i].get("fontId", "0")) for i in title_styles}
    for index, font in enumerate(fonts):
        style_font(font, 12 if index in title_fonts else 10)
    for border in borders:
        for side in border:
            if side.get("style"):
                border_side(border, etree.QName(side).localname)

    # The archived column-header style used a gray fill. Use two thin rules
    # on that row so headers remain legible in the unshaded submission tables.
    fills = root.find(tag("fills"))
    header_fills = {
        index for index, fill in enumerate(fills)
        if fill.find(f".//{tag('fgColor')}[@rgb='FFF2F2F2']") is not None
    }
    if header_fills:
        header_border = etree.SubElement(borders, tag("border"))
        for edge in ("left", "right", "top", "bottom", "diagonal"):
            etree.SubElement(header_border, tag(edge))
        for edge in ("top", "bottom"):
            border_side(header_border, edge)
        borders.set("count", str(len(borders)))
    for group in (root.find(tag("cellStyleXfs")), cell_formats):
        for xf in group:
            if int(xf.get("fillId", "0")) in header_fills:
                xf.set("borderId", str(len(borders) - 1))
                xf.set("applyBorder", "1")
            xf.set("fillId", "0")
            xf.attrib.pop("applyFill", None)
    for fill in list(fills)[2:]:
        fills.remove(fill)
    fills.set("count", str(len(fills)))
    return root


def clean_worksheet(root, strings):
    sheet_data = root.find(tag("sheetData"))
    gutter_cells = [cell for row in sheet_data for cell in row.findall(tag("c"))
                    if GUTTER.fullmatch(cell.get("r", ""))]
    removed = 0
    if all(cell.find(tag("f")) is None and cell_text(cell, strings) in (None, "", "x") for cell in gutter_cells):
        for cell in gutter_cells:
            if cell_text(cell, strings) == "x":
                cell.getparent().remove(cell)
                removed += 1
    for parent, child in (("sheetPr", "tabColor"), (None, "conditionalFormatting")):
        owner = root.find(tag(parent)) if parent else root
        if owner is not None:
            for item in owner.findall(tag(child)):
                owner.remove(item)
    for item in root.findall(".//{*}conditionalFormattings"):
        item.getparent().remove(item)
    return removed


def write_text(cell, value):
    if cell.get("t") == "str":
        cell.find(tag("v")).text = value
        return
    for element in cell.findall(tag("v")) + cell.findall(tag("is")):
        cell.remove(element)
    cell.set("t", "inlineStr")
    text = etree.SubElement(etree.SubElement(cell, tag("is")), tag("t"))
    if value != value.strip():
        text.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    text.text = value


def add_source_links(sheet, links, relationships, workspace_root, link_directory):
    hyperlinks = node(sheet, "hyperlinks", before=(
        "printOptions", "pageMargins", "pageSetup", "headerFooter", "drawing", "legacyDrawing", "extLst",
    ))
    existing = {link.get("ref") for link in hyperlinks}
    identifiers = {link.get("Id") for link in relationships}
    next_id = 1
    for address, archived_path in links:
        if address in existing:
            continue
        while f"rId{next_id}" in identifiers:
            next_id += 1
        identifier = f"rId{next_id}"
        next_id += 1
        relative = relpath(workspace_root / archived_path, link_directory)
        etree.SubElement(relationships, f"{{{RELATIONSHIPS}}}Relationship", Id=identifier,
                         Type=f"{OFFICE_REL}/hyperlink", Target=quote(Path(relative).as_posix(), safe="/"),
                         TargetMode="External")
        etree.SubElement(hyperlinks, tag("hyperlink"), ref=address,
                         attrib={f"{{{OFFICE_REL}}}id": identifier})


def fit_translated_rows(styles):
    font_name = "Times-Roman"
    system_font = Path(os.environ.get("LIVER_MR_FONT_DIR", "licensed-times-new-roman")) / "Times New Roman.ttf"
    if system_font.is_file():
        font_name = "SubmissionWorkbookTimes"
        pdfmetrics.registerFont(TTFont(font_name, str(system_font)))
    formats = styles.find(tag("cellXfs"))
    wrap_styles = {}

    @lru_cache(maxsize=32768)
    def line_count(text, width):
        lines = 0
        space = pdfmetrics.stringWidth(" ", font_name, 10)
        for line in text.splitlines():
            lines += 1
            line_width = 0
            for word in line.split():
                word_width = pdfmetrics.stringWidth(word, font_name, 10)
                if line_width and line_width + space + word_width > width:
                    lines += 1
                    line_width = 0
                if word_width > width:
                    more_lines = ceil(word_width / width) - 1
                    lines += more_lines
                    word_width -= more_lines * width
                line_width += word_width + (space if line_width else 0)
        return lines

    def wrap(cell):
        style = int(cell.get("s", "0"))
        alignment = formats[style].find(tag("alignment"))
        if alignment is not None and alignment.get("wrapText") == "1":
            return
        if style not in wrap_styles:
            copied = deepcopy(formats[style])
            node(copied, "alignment", before=("protection", "extLst")).set("wrapText", "1")
            copied.set("applyAlignment", "1")
            wrap_styles[style] = len(formats)
            formats.append(copied)
            formats.set("count", str(len(formats)))
        cell.set("s", str(wrap_styles[style]))

    def fit(cell, text, widths):
        col = 0
        for letter in cell.get("r").rstrip("0123456789"):
            col = col * 26 + ord(letter) - 64
        if col not in widths:
            return
        width = max(10, (widths[col] * 6.7 - 8) * 0.75)
        lines = line_count(text, width)
        if lines <= 1:
            return
        wrap(cell)
        row = cell.getparent()
        height = min(409, 14.5 * lines + 1)
        if height > float(row.get("ht", "14")):
            row.set("ht", f"{height:g}")
            row.set("customHeight", "1")

    return fit


def normalize_sheet(sheet, strings, normalize, fit_label):
    changed = 0
    links = []
    issues = []
    widths = {position: float(col.get("width")) for col in sheet.findall(f"./{tag('cols')}/{tag('col')}")
              for position in range(int(col.get("min")), int(col.get("max")) + 1)}
    for row in sheet.find(tag("sheetData")):
        source_names = set()
        cells = row.findall(tag("c"))
        for cell in cells:
            address = cell.get("r")
            if cell.get("t") not in ("str", "s", "inlineStr") or cell.find(tag("f")) is not None:
                continue
            value = cell_text(cell, strings)
            if not value:
                continue
            provenance = PROJECT_PATH.fullmatch(value)
            if provenance and INTERNAL.search(provenance[2]):
                path = provenance[2]
                label = path_label(path)
                if provenance[1]:
                    english = f"Source file  {label}"
                elif Path(path).name in source_names:
                    english = "Open archived source"
                else:
                    english = label
                links.append((address, path))
            else:
                english = normalize(value)
                if re.fullmatch(r"[^/]+\.(?:csv|tsv|md|txt|pdf)", value):
                    source_names.add(value)
                    if INTERNAL.search(value):
                        english = path_label(value)
            if english != value:
                write_text(cell, english)
                if len(cells) > 1:
                    fit_label(cell, english, widths)
                changed += 1
            if HAN.search(english) or remaining_internal(english):
                issues.append((address, english))
    return changed, links, issues


def export_workbook(source, target, label_map, link_directory):
    author = read_author_labels(label_map)
    normalize = label_replacer(author)
    workspace_root = next((parent.parent for parent in source.resolve().parents if parent.name == "outputs"), Path.cwd())
    with ZipFile(source) as archive:
        shared = etree.fromstring(archive.read("xl/sharedStrings.xml")) if "xl/sharedStrings.xml" in archive.namelist() else ()
        strings = ["".join(item.itertext()) for item in shared]
        sheets = {name: etree.fromstring(archive.read(name))
                  for name in archive.namelist() if SHEET_PART.fullmatch(name)}
        title_styles = {int(cell.get("s", "0"))
                        for sheet in sheets.values()
                        for cell in sheet.findall(f".//{tag('c')}[@r='B2']")}
        styles = style_workbook(etree.fromstring(archive.read("xl/styles.xml")), title_styles)
        fit_label = fit_translated_rows(styles)
        changed = {}
        theme_path = "xl/theme/theme1.xml"
        if theme_path in archive.namelist():
            theme = etree.fromstring(archive.read(theme_path))
            for face in theme.findall(f".//{{{DRAWING}}}fontScheme//{{{DRAWING}}}latin"):
                face.set("typeface", FONT)
            changed[theme_path] = xml_bytes(theme)
        removed = 0
        normalized = 0
        unresolved = Counter()
        for name, tree in sheets.items():
            removed += clean_worksheet(tree, strings)
            changed_labels, links, issues = normalize_sheet(tree, strings, normalize, fit_label)
            normalized += changed_labels
            unresolved.update(value for _, value in issues)
            if links:
                relationships_path = f"xl/worksheets/_rels/{Path(name).name}.rels"
                if relationships_path in archive.namelist():
                    relationships = etree.fromstring(archive.read(relationships_path))
                else:
                    relationships = etree.Element(f"{{{RELATIONSHIPS}}}Relationships", nsmap={None: RELATIONSHIPS})
                add_source_links(tree, links, relationships, workspace_root, link_directory)
                changed[relationships_path] = xml_bytes(relationships)
            changed[name] = xml_bytes(tree)
        if unresolved:
            examples = "\n".join(f"  {count} × {value}" for value, count in unresolved.most_common(20))
            raise ValueError(f"{len(unresolved)} distinct labels still contain Chinese or a project code:\n{examples}")
        changed["xl/styles.xml"] = xml_bytes(styles)
        with ZipFile(target, "w") as output:
            for item in archive.infolist():
                name = item.filename
                output.writestr(item, changed[name] if name in changed else archive.read(name))
            for name in changed.keys() - set(archive.namelist()):
                output.writestr(name, changed[name])
    return len(sheets), removed, normalized, len(author)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="assembled supplemental workbook")
    parser.add_argument("output", type=Path, help="submission workbook")
    parser.add_argument("--label-map", type=Path, default=Path(__file__).with_name("zh_en_label_map.py"),
                        help="author glossary containing dictionary M")
    parser.add_argument("--link-directory", type=Path, help="final workbook folder when building to staging")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(prefix=".submission-", suffix=".xlsx", dir=args.output.parent, delete=False) as output:
        staged = Path(output.name)
    try:
        count, removed, normalized, glossary_count = export_workbook(
            args.source, staged, args.label_map, (args.link_directory or args.output.parent).resolve(),
        )
        staged.chmod(args.source.stat().st_mode & 0o777)
        staged.replace(args.output)
    finally:
        staged.unlink(missing_ok=True)
    print(f"Formatted {count} worksheets using {glossary_count} author labels. "
          f"Normalized {normalized} cells and removed {removed} gutter markers.")


if __name__ == "__main__":
    main()
