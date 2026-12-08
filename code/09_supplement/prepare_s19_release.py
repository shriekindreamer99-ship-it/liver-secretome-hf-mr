#!/usr/bin/env python3
"""Keep only the two S19 summary panels while preserving frozen cell payloads."""

from argparse import ArgumentParser
from os.path import relpath
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from urllib.parse import quote, unquote
from zipfile import ZipFile

from lxml import etree


REPO = Path(__file__).resolve().parents[2]
SPREADSHEET = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
OFFICE_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
S19_SUMMARIES = {"Reference coverage and published effects", "Published Fenland colocalization models"}
S19_EXCLUDED = {"Selected estimates by instrument role", "7210 variant-outcome coverage records",
                "Fenland variant identity checks"}
S19_NOTE = ("Table S19 reports summary results. Complete regional summary statistics are available "
            "from the original data providers.")


def tag(name):
    return f"{{{SPREADSHEET}}}{name}"


def xml_bytes(root):
    return etree.tostring(root, encoding="UTF-8", xml_declaration=True, standalone=True)


def text(cell):
    if cell is None:
        return ""
    if cell.get("t") == "inlineStr":
        return "".join(cell.find(tag("is")).itertext())
    return cell.findtext(tag("v"), default="")


def cell_at(row, column):
    return row.find(f"{tag('c')}[@r='{column}{row.get('r')}']")


def remove_and_shift(tree, removed):
    for row in list(tree.find(tag("sheetData"))):
        n = int(row.get("r"))
        if n in removed:
            row.getparent().remove(row)
            continue
        n_new = n - sum(position < n for position in removed)
        if n_new != n:
            row.set("r", str(n_new))
            for c in row.findall(tag("c")):
                c.set("r", re.sub(r"\d+$", str(n_new), c.get("r")))


def trim_s19(tree):
    sheet_data = tree.find(tag("sheetData"))
    markers = {text(cell_at(row, "B")): int(row.get("r")) for row in sheet_data}
    if not S19_SUMMARIES <= markers.keys():
        raise ValueError("S19 is missing a summary panel")
    note_cell = cell_at(sheet_data.find(f"{tag('row')}[@r='7']"), "B")
    if S19_NOTE not in text(note_cell):
        note_cell.find(tag("v")).text = text(note_cell) + " " + S19_NOTE
    present = S19_EXCLUDED & markers.keys()
    if not present:
        return 0
    if present != S19_EXCLUDED:
        raise ValueError("S19 variant-level panels are partially present")
    first_removed = markers["Selected estimates by instrument role"]
    end = markers["Published Fenland colocalization models"]
    assert all(first_removed <= markers[title] < end for title in S19_EXCLUDED)
    removed = set(range(first_removed, end))
    assert tree.find(tag("hyperlinks")) is None
    remove_and_shift(tree, removed)
    return len(removed)


def trim_dictionary(tree):
    removed = {int(row.get("r")) for row in tree.find(tag("sheetData"))
               if text(cell_at(row, "B")) == "S19" and text(cell_at(row, "C")) in S19_EXCLUDED}
    if not removed:
        return 0
    for link in tree.findall(f"./{tag('hyperlinks')}/{tag('hyperlink')}"):
        address = link.get("ref")
        match = re.fullmatch(r"([A-Z]+)(\d+)", address)
        if match:
            column, row = match.groups()
            assert int(row) not in removed
            link.set("ref", column + str(int(row) - sum(n < int(row) for n in removed)))
        location = link.get("location", "")
        target = re.fullmatch(r"('Dictionary'![A-Z]+)(\d+)", location)
        if target:
            row = int(target[2])
            assert row not in removed
            link.set("location", target[1] + str(row - sum(n < row for n in removed)))
    remove_and_shift(tree, removed)
    return len(removed)


def archive_parts(workbook):
    sheets = etree.fromstring(workbook.read("xl/workbook.xml")).find(tag("sheets"))
    rels = etree.fromstring(workbook.read("xl/_rels/workbook.xml.rels"))
    paths = {rel.get("Id"): rel.get("Target").lstrip("/") for rel in rels}
    parts = {}
    for sheet in sheets:
        path = paths[sheet.get(f"{{{OFFICE_REL}}}id")]
        parts[sheet.get("name")] = path if path.startswith("xl/") else "xl/" + path
    return parts


def portable_targets(workbook, source, changes):
    """Point release-copy links to shared artifacts or to the published provider register."""
    publication_dir = REPO / "results/supplemental"
    source_outputs = next((p for p in source.parents if p.name == "outputs"), None)
    for path in workbook.namelist():
        if not re.fullmatch(r"xl/worksheets/_rels/sheet\d+\.xml\.rels", path):
            continue
        root = etree.fromstring(workbook.read(path))
        for rel in root:
            if not rel.get("Type", "").endswith("/hyperlink") or rel.get("TargetMode") != "External":
                continue
            target = rel.get("Target", "")
            if target.startswith(("http://", "https://", "mailto:")):
                continue
            full_path = (source.parent / unquote(target)).resolve()
            public_path = REPO / "data_sources/README.md"
            if full_path.is_relative_to(REPO) and full_path.is_file():
                public_path = full_path
            elif source_outputs is not None and full_path.is_relative_to(source_outputs):
                path_in_outputs = full_path.relative_to(source_outputs)
                candidate = REPO / "results/frozen" / path_in_outputs
                if candidate.is_file():
                    public_path = candidate
            rel.set("Target", quote(Path(relpath(public_path, publication_dir)).as_posix(), safe="/"))
        changes[path] = xml_bytes(root)


def export(source, output, release_copy=False):
    source = source.resolve()
    with ZipFile(source) as workbook:
        parts = archive_parts(workbook)
        s19_name = next(name for name in parts if name.startswith("S19 "))
        s19 = etree.fromstring(workbook.read(parts[s19_name]))
        dictionary = etree.fromstring(workbook.read(parts["Dictionary"]))
        rows_removed = trim_s19(s19)
        fields_removed = trim_dictionary(dictionary)
        changes = {parts[s19_name]: xml_bytes(s19), parts["Dictionary"]: xml_bytes(dictionary)}
        if release_copy:
            portable_targets(workbook, source, changes)
        with ZipFile(output, "w") as out:
            for item in workbook.infolist():
                out.writestr(item, changes[item.filename] if item.filename in changes else workbook.read(item))
    return rows_removed, fields_removed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--release-copy", action="store_true", help="rebase file hyperlinks for the public repository")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(prefix=".s19-", suffix=".xlsx", dir=args.output.parent, delete=False) as staged:
        path = Path(staged.name)
    try:
        removed, fields = export(args.source, path, args.release_copy)
        path.chmod(0o644)
        path.replace(args.output)
    finally:
        path.unlink(missing_ok=True)
    print(f"Removed {removed} worksheet rows and {fields} dictionary definitions.")


if __name__ == "__main__":
    main()
