import csv
import hashlib
import io
import re
from pathlib import Path
from zipfile import ZipFile

work, output = Path("work"), Path("outputs")
anchor = ["HAMP", "SELENOP", "TF", "CP", "HP", "HPX", "FGF21"]
fields = ["gene", "ensembl_id", "hpa_rna_tissue_specificity", "hpa_tissue_specific_nTPM",
          "hpa_secretome_location", "uniprot", "chr_hg38", "gene_start_hg38", "gene_end_hg38",
          "hpa_version", "hpa_download_date", "source"]

with ZipFile(work / "hpa26.tsv.zip") as archive, archive.open("proteinatlas.tsv") as bytes_file:
    rows = list(csv.DictReader(io.TextIOWrapper(bytes_file, encoding="utf-8"), delimiter="\t"))

def project(row, source):
    lo, hi = map(int, row["Position"].split("-"))
    return dict(zip(fields, [row["Gene"], row["Ensembl"], row["RNA tissue specificity"],
                            row["RNA tissue specific nTPM"], row["Secretome location"], row["Uniprot"],
                            row["Chromosome"], lo, hi, "26.0", "2026-12-02", source]))

objective = {
    r["Ensembl"]: project(r, "objective") for r in rows
    if r["RNA tissue specificity"] in {"Tissue enriched", "Group enriched"}
    and re.search(r"(?:^|;)\s*liver\s*:", r["RNA tissue specific nTPM"], re.I)
    and r["Secretome location"] == "Secreted to blood"
}
anchors = {r["Ensembl"]: project(r, "anchor") for r in rows if r["Gene"] in anchor}
assert {r["gene"] for r in anchors.values()} == set(anchor) and len(anchors) == 7
locked = {**objective, **anchors}
for key in objective.keys() & anchors.keys():
    locked[key]["source"] = "both"

def save(name, data):
    path = output / name
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(data, key=lambda r: (r["gene"], r["ensembl_id"])))
    return hashlib.sha256(path.read_bytes()).hexdigest()

save("list_objective.csv", [{**r, "source": "objective"} for r in objective.values()])
save("list_anchor.csv", [{**r, "source": "anchor"} for r in anchors.values()])
digest = save("list_locked.csv", locked.values())
(work / "locked.sha256").write_text(digest + "\n")
print(len(rows), len(objective), len(anchors), len(locked), digest)
for row in anchors.values():
    print(row["gene"], row["source"], row["hpa_rna_tissue_specificity"], row["hpa_secretome_location"])
