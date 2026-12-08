#!/usr/bin/env python3
"""Reproduce the post hoc external check using the publisher's S8 and S9 workbook.

Download the Supplemental Tables XLSX linked by the PMC article
(https://pmc.ncbi.nlm.nih.gov/articles/PMC12912791/) from
https://pmc.ncbi.nlm.nih.gov/articles/instance/12912791/bin/NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx
and save it at ../private-data/njoroge/NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx
relative to the repository root. Alternatively, pass its path via --workbook.
"""

import csv
import hashlib
import json
import math
import re
from collections import Counter
from dataclasses import dataclass
from argparse import ArgumentParser
from pathlib import Path
from statistics import NormalDist

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT = ROOT / "results/recheck/external_check"
FIXED = ROOT / "results/figure_source/supp/FigS4_fixed_figure3b.csv"
LOCATORS = ROOT / "results/Table_S27.csv"
SOURCE = (ROOT.parent / "private-data/njoroge"
          / "NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx")
SOURCE_SHA256 = "338ba23015a020c38a577a094a7270d9954e8448715c75a5b77eb59e255ee4db"
Z95 = NormalDist().inv_cdf(0.975)
NULL = 1.0


@dataclass(frozen=True)
class Estimate:
    row: int
    seqid: str
    symbol: str
    beta: float
    se: float
    p: float

    @property
    def interval(self):
        return tuple(math.exp(value) for value in
                     (self.beta, self.beta - Z95 * self.se, self.beta + Z95 * self.se))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sequence_id(value):
    match = re.fullmatch(r"(?:seqid[_.-]?|seq[_.-]?)?(\d+)[_-](\d+)", str(value).strip(), re.I)
    return "-".join(match.groups()) if match else None


def selected_proteins(path):
    with path.open(newline="", encoding="utf-8") as src:
        return [r for r in csv.DictReader(src)
                if r["pairable"] == "True" and r["fixed_associated"] == "True"]


def original_class(row):
    return "A′" if row["fixed_a_prime"] == "True" else row["fixed_category"]


def extract(sheet, offset, effect_offset):
    indexed = {}
    for n, values in enumerate(sheet.iter_rows(min_row=3, values_only=True), 3):
        seqid = sequence_id(values[offset])
        if seqid is None:
            continue
        symbol = str(values[offset + 1] or "").strip()
        numeric = values[effect_offset:effect_offset + 3]
        assert seqid not in indexed, (sheet.title, seqid)
        assert len(numeric) == 3, (sheet.title, n)
        assert all(isinstance(x, (float, int)) and math.isfinite(x) for x in numeric)
        beta, se, p = numeric
        assert se > 0 and 0 <= p <= 1, (sheet.title, n)
        indexed[seqid] = Estimate(n, seqid, symbol, beta, se, p)
    return indexed


def classify_identity(entry, gene):
    if entry.symbol.upper() == gene:
        return "Exact SeqId and gene symbol"
    if (entry.seqid, gene, entry.symbol.upper()) == ("4153-11", "SERPINA3", "SERPINA3;KLK3"):
        return "Exact SeqId; documented binding to SERPINA3 and KLK3"
    raise ValueError(f"Unverified identity for {gene}, {entry.seqid}: {entry.symbol}")


def compare_direction(hr, shah_hr):
    if hr == NULL or shah_hr == NULL:
        return "No direction"
    return "Direction consistent" if (hr > NULL) == (shah_hr > NULL) else "Opposite direction"


def includes_null(low, high):
    return low <= NULL <= high


def classify(hr, low, high, g_low, g_high):
    if hr == NULL:
        return "Unclassifiable (external HR = 1)", None
    if hr > NULL and g_high < hr:
        return ("A′" if g_high < NULL else "A"), g_high < low and low > NULL
    if hr < NULL and g_low > hr:
        return ("A′" if g_low > NULL else "A"), g_low > high and high < NULL
    if g_low <= hr <= g_high:
        return ("B" if includes_null(g_low, g_high) else "C"), False
    return "C+", False


def format_interval(interval):
    if interval is None:
        return ""
    hr, low, high = interval
    return f"{hr:.3f} ({low:.3f} to {high:.3f})"


def check_model(table, by_row, source_row, gene, seqid, shah_hr):
    if source_row:
        entry = by_row[int(source_row)]
        if entry.seqid != seqid:
            raise ValueError(f"Source row {source_row} does not match {gene}, {seqid}")
    else:
        if seqid in table:
            raise ValueError(f"Missing source locator for {gene}, {seqid}")
        entry = None
    if entry is None:
        other_ids = [r.seqid for r in table.values() if gene in r.symbol.upper().split(";")]
        detail = ("Frozen SeqId absent; same-symbol probes present (" + ", ".join(sorted(other_ids)) + ")"
                  if other_ids else "Frozen SeqId absent; gene symbol also absent")
        return None, detail, "", None
    hr, low, high = entry.interval
    return entry, classify_identity(entry, gene), compare_direction(hr, shah_hr), includes_null(low, high)


def write_csv(path, data):
    with path.open("w", encoding="utf-8", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    if not args.workbook.is_file():
        parser.error(f"Download the Supplemental Tables workbook to {args.workbook}; see --help.")
    source_hash = digest(args.workbook)
    if source_hash != SOURCE_SHA256:
        parser.error("Provider workbook SHA-256 differs from the analysis input.")
    rules = ROOT / "protocol/external_cohort_rules.md"
    rule_digest = digest(rules)
    if rule_digest != rules.with_suffix(".sha256").read_text().split()[0]:
        parser.error("The locked external-check rule file does not match its SHA-256.")
    cohort = selected_proteins(FIXED)
    assert len(cohort) == len({row["gene"] for row in cohort}) == 25
    assert Counter(map(original_class, cohort)) == {"A": 22, "A′": 1, "B": 2}

    book = load_workbook(args.workbook, read_only=True, data_only=True)
    labels = {
        "pooled": "ST9. Meta-Analysis HF",
        "chs": "ST8. CHS & AGES-RS HF",
        "ages_rs": "ST8. CHS & AGES-RS HF",
    }
    with LOCATORS.open(encoding="utf-8", newline="") as f:
        locators = {row["Protein"]: row for row in csv.DictReader(f)}
    assert len(locators) == 25
    pooled = extract(book[labels["pooled"]], 0, 2)
    chs = extract(book[labels["chs"]], 0, 2)
    ages = extract(book[labels["ages_rs"]], 7, 9)
    book.close()
    model_rows = tuple({entry.row: entry for entry in table.values()} for table in (pooled, chs, ages))
    assert len(pooled) == 4404 and pooled.keys() == chs.keys() == ages.keys()
    significant = {sid for sid, row in pooled.items() if row.p < 0.05 / len(pooled)}
    assert len(significant) == 128

    supplement = []
    figure = []
    margins = []
    for row in cohort:
        gene, sid = row["gene"], sequence_id(row["fixed_seqid"])
        shah = tuple(float(row[k]) for k in ("fixed_hr", "fixed_ci_low", "fixed_ci_high"))
        genetic = tuple(float(row[k]) for k in ("genetic_or", "genetic_ci_low", "genetic_ci_high"))
        locator = locators[gene]
        if locator["Shah SomaScan SeqId"] != sid:
            raise ValueError(f"Source locator has the wrong SeqId for {gene}")
        pairs = (("S9", "pooled", pooled), ("S8 CHS", "chs", chs), ("S8 AGES-RS", "ages_rs", ages))
        observations = []
        for (prefix, label, table), by_row in zip(pairs, model_rows, strict=True):
            if locator[f"{prefix} worksheet"] != labels[label]:
                raise ValueError(f"Source locator has the wrong worksheet for {gene}, {prefix}")
            observations.append(check_model(table, by_row, locator[f"{prefix} Excel row"], gene, sid, shah[0]))
        (s9, s9_identity, direction, s9_null), (s8_chs, chs_identity, chs_direction, chs_null), (
            s8_ages, ages_identity, ages_direction, ages_null
        ) = observations
        interval = None if s9 is None else s9.interval
        categories = ("", None) if s9 is None else classify(*interval, genetic[1], genetic[2])
        category, strict = categories
        binding_note = "S8 AGES-RS annotates SERPINA3;KLK3; HPA confirms the fixed reagent also binds KLK3" if sid == "4153-11" else ""
        boundary = ""
        if s9 is not None:
            hr, low, high = interval
            comparisons = (("pooled HR = 1", hr, NULL), ("pooled lower CI = 1", low, NULL),
                           ("pooled upper CI = 1", high, NULL),
                           ("genetic lower CI = pooled HR", genetic[1], hr),
                           ("genetic upper CI = pooled HR", genetic[2], hr),
                           ("genetic upper CI = pooled lower CI", genetic[2], low),
                           ("genetic lower CI = pooled upper CI", genetic[1], high))
            boundary = "; ".join(label for label, a, b in comparisons if a == b)
            margins.extend((abs(math.log(a) - math.log(b)), gene, label) for label, a, b in comparisons)

        common = {
            "Protein": gene,
            "Shah SomaScan SeqId": sid,
            "S9 match status": "Matched" if s9 else "Unmatched",
            "S9 matching detail": s9_identity,
            "S8 CHS match status": "Matched" if s8_chs else "Unmatched",
            "S8 CHS matching detail": chs_identity,
            "S8 AGES-RS match status": "Matched" if s8_ages else "Unmatched",
            "S8 AGES-RS matching detail": ages_identity,
            "Genetic assay": row["genetic_assay"],
            "Genetic exposure platform": row["genetic_platform"],
            "Shah–genetic assay mapping": row["observational_match_level"],
            "Reagent annotation note": binding_note,
        }
        supplement.append({
            **common,
            "Shah HR (95% CI)": format_interval(shah),
            "Njoroge pooled HR (95% CI)": format_interval(interval),
            "Njoroge CHS HR (95% CI)": format_interval(s8_chs.interval if s8_chs else None),
            "Njoroge AGES-RS HR (95% CI)": format_interval(s8_ages.interval if s8_ages else None),
            "HERMES2 RR (95% CI)": format_interval(genetic),
            "Original class": original_class(row),
            "External class": category,
            "Strict A": strict,
            "Direction consistency": direction,
            "Pooled external 95% CI includes 1": s9_null,
            "CHS direction versus Shah": chs_direction,
            "CHS 95% CI includes 1": chs_null,
            "AGES-RS direction versus Shah": ages_direction,
            "AGES-RS 95% CI includes 1": ages_null,
            "Boundary equality": boundary,
            "S9 Excel row": s9.row if s9 else None,
            "S8 CHS Excel row": s8_chs.row if s8_chs else None,
            "S8 AGES-RS Excel row": s8_ages.row if s8_ages else None,
        })
        display = {
            "protein": gene,
            "shah_seqid": sid,
            "shah_hr": row["fixed_hr"], "shah_ci_low": row["fixed_ci_low"], "shah_ci_high": row["fixed_ci_high"],
            "hermes2_rr": row["genetic_or"], "hermes2_ci_low": row["genetic_ci_low"], "hermes2_ci_high": row["genetic_ci_high"],
            "original_class": original_class(row),
            "external_class": category,
            "external_a_prime": category == "A′" if s9 else None,
            "external_c_plus": category == "C+" if s9 else None,
            "strict_a": strict,
            "genetic_assay": row["genetic_assay"],
            "genetic_platform": row["genetic_platform"],
            "shah_genetic_mapping": row["observational_match_level"],
            "reagent_annotation_note": binding_note,
            "shah_source_row": row["fixed_source_row"],
            "boundary_equality": boundary,
        }
        for key, est, identity, sign, crosses in (
            ("njoroge_s9", s9, s9_identity, direction, s9_null),
            ("chs_s8", s8_chs, chs_identity, chs_direction, chs_null),
            ("ages_rs_s8", s8_ages, ages_identity, ages_direction, ages_null),
        ):
            vals = (None,)*3 if est is None else est.interval
            values = {
                "seqid": est.seqid if est else "",
                "source_symbol": est.symbol if est else "",
                "matched": est is not None,
                "match_detail": identity,
                "hr": vals[0], "ci_low": vals[1], "ci_high": vals[2],
                "beta": est.beta if est else None,
                "se": est.se if est else None,
                "source_p": est.p if est else None,
                "direction_vs_shah": sign,
                "ci_includes_1": crosses,
                "source_sheet": labels[{"njoroge_s9":"pooled","chs_s8":"chs","ages_rs_s8":"ages_rs"}[key]],
                "source_excel_row": est.row if est else None,
            }
            display.update({f"{key}_{k}": v for k, v in values.items()})
        figure.append(display)

    ok = [r for r in figure if r["njoroge_s9_matched"]]
    is_a = {"A", "A′"}
    agree = "Direction consistent"
    summary = {
        "workbook_sha256": source_hash, "fixed_input_sha256": digest(FIXED), "rules_sha256": rule_digest,
        "published_s9": len(pooled), "s9_bonferroni": len(significant),
        "s9_nominal": sum(x.p < 0.05 for x in pooled.values()),
        "m": len(ok),
        "counts": dict(Counter(r["external_class"] for r in ok)),
        "a_genes": [r["protein"] for r in ok if r["external_class"] in is_a],
        "b_genes": [r["protein"] for r in ok if r["external_class"] == "B"],
        "c_genes": [r["protein"] for r in ok if r["external_class"] in {"C","C+"}],
        "strict_a_genes": [r["protein"] for r in ok if r["strict_a"]],
        "direction_consistent": sum(r["njoroge_s9_direction_vs_shah"] == agree for r in ok),
        "direction_consistent_ci_excludes_null": sum(r["njoroge_s9_direction_vs_shah"] == agree and not r["njoroge_s9_ci_includes_1"] for r in ok),
        "direction_opposite": [r["protein"] for r in ok if r["njoroge_s9_direction_vs_shah"] == "Opposite direction"],
        "direction_none": [r["protein"] for r in ok if r["njoroge_s9_direction_vs_shah"] == "No direction"],
        "direction_and_a": sum(r["njoroge_s9_direction_vs_shah"] == agree and r["external_class"] in is_a for r in ok),
        "direction_and_strict_a": sum(r["njoroge_s9_direction_vs_shah"] == agree and r["strict_a"] for r in ok),
        "closer_to_null": sum(abs(r["njoroge_s9_hr"] - NULL) < abs(float(r["shah_hr"]) - NULL) for r in ok),
        "cohort_models": {},
        "unmatched": {r["protein"]:r["njoroge_s9_match_detail"] for r in figure if not r["njoroge_s9_matched"]},
        "nearest_boundary_log_margin": min(margins),
        "exact_boundary_rows": [r["protein"] for r in ok if r["boundary_equality"]],
    }
    for key in ("chs_s8","ages_rs_s8"):
        matched = [r for r in figure if r[f"{key}_matched"]]
        summary["cohort_models"][key] = {
            "m": len(matched),
            "consistent": sum(r[f"{key}_direction_vs_shah"] == agree for r in matched),
            "consistent_ci_excludes_null": sum(r[f"{key}_direction_vs_shah"] == agree and not r[f"{key}_ci_includes_1"] for r in matched),
            "opposite": [r["protein"] for r in matched if r[f"{key}_direction_vs_shah"] == "Opposite direction"],
        }
    assert len(supplement) == len(figure) == 25
    assert set(summary["strict_a_genes"]) <= set(summary["a_genes"])
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "Table_S27.csv", supplement)
    write_csv(args.output / "Fig_S4_source_data.csv", figure)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
