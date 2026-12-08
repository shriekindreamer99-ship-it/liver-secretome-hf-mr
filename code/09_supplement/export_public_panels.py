#!/usr/bin/env python3
"""Export permitted panel views from the author-owned frozen Supplemental Data workbook."""
from argparse import ArgumentParser
import csv
from pathlib import Path
import re

from openpyxl import load_workbook

S19_SUMMARIES = {"Reference coverage and published effects", "Published Fenland colocalization models"}
DROP_MEASUREMENTS = re.compile(
    r"(?:^|_)(?:"
    r"bx|by|sx|sy|eaf|maf|logp|mlog10p|"
    r"(?:exposure|outcome)_(?:aligned_)?(?:beta|se|p|neg_log10_p)(?:_|$)|"
    r"(?:beta|se)_outcome(?:_aligned)?(?:_|$)|original_outcome_p|"
    r"lead_(?:beta|se|p|neg_log10_p)(?:_|$)|"
    r"(?:proxy|original_lead|candidate)_(?:pQTL|eQTL)_(?:beta|se)|"
    r"pQTL_beta|outcome_snp_se|candidate_eqtl_beta|"
    r"eqtl_region_min_p|(?:outcome_region_min_p|exposure_region_max_neg_log10_p)|"
    r"liver_(?:same_snp|best)_(?:beta|se|p)(?:_|$)|"
    r"(?:min_gene_eqtl_p|min_gtex_liver_p|gtex_best_nominal_p|rs1801689_lipid_p|region_comparator_min_p|region_lipid_min_p)|"
    r"(?:fixed|random|hunt3|aric_v3|aric_v5)_(?:hr|log_hr|ci_low|ci_high|log_ci_low|log_ci_high|bonferroni_p|source_row|seqid)|"
    r"source_row|slice_file"
    r")(?:_|$)", re.I
)

def collect(sheet):
    title = None
    headers = None
    records = []
    for n, cells in enumerate(sheet.iter_rows(min_row=8), 8):
        values = [c.value for c in cells[1:]]
        if not any(v is not None for v in values):
            if title and headers:
                yield title, headers, records
                title, headers, records = None, None, []
            continue
        lead = cells[1]
        if values[0] is not None and all(value is None for value in values[1:]) and getattr(lead.font, "b", False):
            if title and headers:
                yield title, headers, records
            title, headers, records = str(values[0]), None, []
        elif title and not headers and not str(values[0]).startswith("Source file"):
            headers = values[:max(i for i,v in enumerate(values) if v is not None)+1]
        elif title and headers:
            records.append(values)
    if title and headers:
        yield title, headers, records

def write_panel(table, title, headers, data, folder):
    columns = list(range(len(headers))) if table in (11, 15, 19) else [
        i for i, val in enumerate(headers)
        if not DROP_MEASUREMENTS.search(str(val))
        and not (table == 23 and val in ("pqtl_beta", "eqtl_beta", "heart_beta", "liver_beta"))
    ]
    label = re.sub(r"[^a-z0-9]+", "_", title.lower()).strip("_")
    fn = f"S{table:02d}_{label}.csv"
    with (folder / fn).open("w",encoding="utf-8",newline="") as out:
        writer = csv.writer(out,lineterminator="\n")
        writer.writerow([headers[i] for i in columns])
        writer.writerows([row[i] if i<len(row) else None for i in columns] for row in data)
    return fn, len(data), "column projection" if len(columns)<len(headers) else "archived panel view"

def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("workbook",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    w=load_workbook(args.workbook,read_only=True,data_only=True)
    with (args.output/"panel_index.csv").open("w",newline="",encoding="utf-8") as f:
        index=csv.writer(f,lineterminator="\n")
        index.writerow(["table","archived_panel","release_file","rows","release_treatment"])
        seen=set()
        for sheet in w:
            match=re.match(r"S(\d+) ",sheet.title)
            if not match:
                continue
            table=int(match[1])
            for title,headers,data in collect(sheet):
                if table in range(10,28) and (table != 19 or title in S19_SUMMARIES):
                    seen.add(table)
                    index.writerow([f"S{table}",title,*write_panel(table,title,headers,data,args.output)])
        assert seen==set(range(10,28)),seen
    w.close()

if __name__=="__main__":
    main()
