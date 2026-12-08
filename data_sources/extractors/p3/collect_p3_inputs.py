import csv
import re
from pathlib import Path

WORK = Path("work/p3")
OUTPUT = Path("outputs")


def read_csv(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


GENES = {r["gene"]: r for r in read_csv(OUTPUT / "list_locked.csv")}
ASSAYS = [r for r in read_csv(Path("work/assays.csv")) if r["included"] == "True"]
P8 = set("ALB ANGPTL8 APOC2 C4BPB COLEC10 CPN1 FGB GDF2 HPX IL27 OIT3 SERPINA6".split())
STAGE_A = read_csv(OUTPUT / "iv_availability.csv")
STAGE_A_MAIN = {r["gene"] for r in STAGE_A if r["assessment"] == "confirmed"}
TARGET = STAGE_A_MAIN | P8
MAPPING = {(r["platform"], r["assay"]): r["gene"] for r in ASSAYS if r["gene"] in TARGET}
UKB_PREFIXES = {(assay.replace(":", "_") + "_").casefold(): assay
                for platform, assay in MAPPING if platform == "UKB_PPP"}
SOURCES = []
ROOTS = [Path("private_inputs/decode"),
         Path("private_inputs/downloads"), Path("private_inputs/prior_hf_project"),
         Path("private_inputs/prior_pqtl_project"), WORK / "raw"]
for folder in ROOTS:
    for path in sorted(folder.glob("*.txt.gz")):
        match = re.match(r"(\d+_\d+)_", path.name)
        if match:
            assay = match.group(1)
            platform = "deCODE"
            gene = MAPPING.get((platform, assay))
            if gene:
                SOURCES.append((gene, platform, assay, path))
    for path in sorted(folder.glob("*.tar")):
        matches = [a for prefix, a in UKB_PREFIXES.items() if path.name.casefold().startswith(prefix)]
        if not matches:
            continue
        assert len(matches) == 1, path
        assay = matches[0]
        platform = "UKB_PPP"
        gene = MAPPING.get((platform, assay))
        if gene:
            SOURCES.append((gene, platform, assay, path))

assert len(SOURCES) == len({(p, a) for _, p, a, _ in SOURCES}), "Resolve duplicate source files explicitly."
