import csv
import json
import re
import sys
from pathlib import Path

import requests

from prepare_cis_mr import ROOT, read, write

OUT = Path("outputs")
VEP = "https://rest.ensembl.org/vep/human/region"


def key(r):
    return ' '.join([r["chr"],r["pos"],".",r["ref"],r["alt"],".",".","."])


def run(genes):
    leads = [r for g in genes for r in read(ROOT/f"{g.lower()}_leads.csv")]
    original = {r["gene"]:r for r in read(OUT/"c1_stage1_leads.csv")}
    cache = ROOT/"stage2_vep.json"
    results = json.loads(Path("work/vep_results.json").read_text())
    extras = json.loads(cache.read_text()) if cache.exists() else {}
    results.update(extras)
    pending = sorted({key(r) for r in leads if r["ref"] and key(r) not in results})
    if pending:
        response = requests.post(VEP,headers={"Accept":"application/json"},json={"variants":pending},timeout=(8,45))
        response.raise_for_status()
        vals = {r["input"]:r for r in response.json()}
        assert set(vals)==set(pending)
        extras.update(vals)
        results.update(vals)
        cache.write_text(json.dumps(extras,separators=(",",":"))+"\n")
    extract = {}
    for path in ROOT.glob("batch*_extract.json"):
        for r in json.loads(path.read_text()):
            extract[(r["gene"],r["platform"],r["assay"].replace(":","_"))] = r
    rows = []
    for row in leads:
        gene = row["gene"]
        ensembl = original[gene]["ensembl_id"]
        terms = []
        if row["ref"]:
            x = results[key(row)]
            assert x["assembly_name"]=="GRCh38" and x["allele_string"]==f'{row["ref"]}/{row["alt"]}'
            terms = sorted({t for a in x.get("transcript_consequences",[]) if a["gene_id"]==ensembl and
                            a["variant_allele"]==row["alt"] for t in a["consequence_terms"]})
        entry = extract[(gene,row["platform"],row["assay"])]
        frozen = original[gene]
        rows.append(dict(row,ensembl_id=ensembl,stage1_frozen_snp=frozen["lead_snp"],
                         stage1_same_coordinate_alleles=(row["pos"],row["ref"],row["alt"])==
                         (frozen["pos_hg38"],frozen["ref_hg38"],frozen["alt_hg38"]),
                         same_gene_missense=("yes" if "missense_variant" in terms else "no") if row["ref"] else "",
                         same_gene_consequences="|".join(terms),
                         assay_risk=("单平台、需谨慎，结构变异/assay 风险" if gene=="HP" else
                                     "可能的表位效应" if "missense_variant" in terms else ""),
                         cis_instrument_start=entry["instrument_low"],cis_instrument_end=entry["instrument_high"],
                         source_sample_size_at_lead=row["lead_n"],effect_type=entry["effect_type"],
                         official_md5=entry["official_md5"],archive_sha256=entry["sha256"]))
    write(OUT/"c2_cis_iv_availability.csv",rows)


if __name__=="__main__":
    run(sys.argv[1:])
