"""Load the author glossary and normalize internal labels for publication."""

import ast
from functools import lru_cache
from pathlib import Path
import re


HAN = re.compile(
    r"[\u3400-\u9fff\uf900-\ufaff\U00020000-\U000323af]"
)
INTERNAL = re.compile(
    r"(?<![a-z0-9])(?:p[1-9](?:[ab])?|[abcf][1-6]|t[12]|stage[ _-][a-g])(?![a-z0-9])", re.I
)
PROJECT_PATH = re.compile(r"^(Source file\s+)?((?:outputs|work)/\S.+)$")
STANDALONE_ASSAY = re.compile(r"\b(?:C2|C3|C5|C6|F2|F5)[_:][A-Z][A-Z0-9]{4,}(?:[_:][A-Za-z0-9]+)*\b")
GENE_SYMBOL = re.compile(r"\b(?:C2|C3|C5|C6|F2|F5)\b")
PRIOR = re.compile(r"\b(?:p1|p2)(?=(?:_effective\b| prior\b))")
FIRST_STAGE_F = re.compile(r"first[ _]stage[ _]f\b", re.I)
PROTEIN_FILE = re.compile(r"^[0-9]+_[0-9]+_[A-Z0-9]+_b2_[A-Za-z_]+\.txt\.gz$")

AUTHOR_EXPRESSIONS = tuple((re.compile(pattern), replacement) for pattern, replacement in (
    (r"^P8 full cis / ", "Instrument review, full cis / "),
    (r"^P8$", "Instrument review"),
    (r"\bTwelve P8 reviews\b", "Twelve instrument reviews"),
    (r"\bP8 assignment\b", "Instrument-review assignment"),
    (r"\bF1 is a descriptive direction check\b", "The liver–left ventricle comparison is a descriptive direction check"),
    (r"\bF1 same-allele directions\b", "Liver–left ventricle same-allele directions"),
))

FIELD_NAMES = {
    "p8_assignment": "instrument_review_assignment",
    "stage_A_decode": "initial_screen_decode",
    "stage_A_ukb_ppp": "initial_screen_ukb_ppp",
    "stage_a_assessment": "initial_screen_assessment",
    "stage_a_n_r2_lt_0_1": "initial_screen_n_r2_lt_0_1",
    "stage_a_n_r2_lt_0_001": "initial_screen_n_r2_lt_0_001",
    "stage_a_lead": "initial_screen_lead",
    "stage_a_lead_missense": "initial_screen_lead_missense",
    "Source field names are retained for traceability.": "Workbook field names are shown for traceability.",
}
ENUM_LABELS = {
    "main_p8": "Main pool after instrument review",
    "excluded_p8": "Excluded after instrument review",
    "P8_pending": "Instrument review pending",
    "outside_P8": "Outside the instrument review",
    "outside_P3": "Outside the full cis assay review",
    "stage_A_main": "Main pool from initial eligibility screening",
    "main_stage_A": "Main pool from initial eligibility screening",
    "excluded_stage_A": "Excluded at initial eligibility screening",
    "stage_A_lead_provisional": "Provisional lead from initial screening",
    "stage_A": "Initial instrument screen",
}
PATH_PREFIXES = {"a1", "a2", "a3", "b4", "b5", "c1", "c2", "p3", "p7", "p8", "t1", "t2"}
ACRONYMS = {
    "apoh": "APOH", "hp": "HP", "mst1": "MST1", "ivw": "IVW", "mr": "MR", "iv": "IV",
    "eqtl": "eQTL", "tpm": "TPM", "finngen": "FinnGen", "coloc": "colocalization",
    "dll1": "DLL1", "enpep": "ENPEP", "itih1": "ITIH1", "itih3": "ITIH3",
    "agt": "AGT", "apoa2": "APOA2", "leap2": "LEAP2", "lpa": "LPA", "npw": "NPW", "selenop": "SELENOP",
}


def read_author_labels(path):
    """Read M as data, so importing a glossary cannot run its Python code."""
    file = ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
    for entry in file.body:
        if isinstance(entry, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == "M" for target in entry.targets
        ):
            labels = ast.literal_eval(entry.value)
            if isinstance(labels, dict) and labels and all(
                isinstance(key, str) and key and isinstance(value, str) for key, value in labels.items()
            ):
                return labels
    raise ValueError(f"No usable M label dictionary in {path}")


def label_replacer(author_labels):
    labels = author_labels | {"后验分散": "Indeterminate"}
    substitutions = sorted(labels.items(), key=lambda pair: len(pair[0]), reverse=True)

    @lru_cache(maxsize=32768)
    def replace(value):
        if not HAN.search(value) and not INTERNAL.search(value) and value not in FIELD_NAMES:
            return value
        if HAN.search(value):
            for original, english in substitutions:
                value = value.replace(original, english)
        if value in ENUM_LABELS:
            return ENUM_LABELS[value]
        for original, english in FIELD_NAMES.items():
            value = value.replace(original, english)
        for pattern, english in AUTHOR_EXPRESSIONS:
            value = pattern.sub(english, value)
        value = re.sub(r"\bStage a\b", "Initial screen", value, flags=re.I)
        return re.sub(r"\bP([12]) effective prior\b", r"Effective p\1 prior", value)

    return replace


def remaining_internal(value):
    if value.startswith(("https://", "http://")) or PROTEIN_FILE.fullmatch(value):
        return False
    value = STANDALONE_ASSAY.sub("", value)
    value = GENE_SYMBOL.sub("", value)
    value = PRIOR.sub("", value)
    value = FIRST_STAGE_F.sub("", value)
    return INTERNAL.search(value) is not None


def path_label(path):
    stem = Path(path).stem
    if stem == "c2_instruments":
        return "Complement C2 instruments"
    words = [word for word in stem.split("_") if word.lower() not in PATH_PREFIXES]
    title = " ".join(ACRONYMS.get(word.lower(), word) for word in words)
    return title[:1].upper() + title[1:]
