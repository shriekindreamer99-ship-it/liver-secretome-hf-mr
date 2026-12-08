import csv
import gzip
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import NormalDist

from openpyxl import load_workbook

work = Path("work")
orig = Path("private_inputs/exposure_sources")
with Path("outputs/list_locked.csv").open() as stream:
    locked = {r["gene"]: r for r in csv.DictReader(stream)}

cutoff = -math.log10(5e-8)
goal = "GTEx_v8_Liver"
single_base = set("ACGT")
candidates = {}
assays = []
gtex_status = []
counter = defaultdict(int)

def accession_set(s):
    return {k for k in re.split(r"[,;\s]+", str(s or "")) if k}

def candidate_target(symbol, accession, ensembl=None):
    accessions = accession_set(accession)
    exact = [g for g, r in locked.items() if accessions & accession_set(r["uniprot"])]
    known_id = [g for g, r in locked.items() if ensembl == r["ensembl_id"]]
    if known_id and (not exact or known_id[0] in exact):
        return known_id[0]
    if symbol in exact:
        return symbol
    if symbol == "MST1" and accessions == {"P26927"}:
        # HPA v26 has a blank UniProt field. NCBI Gene 4485 and the assay
        # coordinates confirm P26927 belongs to ENSG00000173531.
        assert locked[symbol]["ensembl_id"] == "ENSG00000173531"
        return symbol
    if len(exact) == 1 and (not symbol or str(symbol) in {"-", "NA"} or symbol not in locked):
        return exact[0]
    if symbol in locked and not accessions:
        return symbol
    return None

def as_logp(p):
    return -math.log10(float(p)) if float(p) > 0 else math.inf

def excel_rows(wb, sheet, header_row):
    it = wb[sheet].iter_rows(min_row=header_row, values_only=True)
    header = ["".join(str(v).split()) for v in next(it)]
    assert len(set(header) - {"None"}) == sum(k != "None" for k in header), header
    for row_index, row in enumerate(it, header_row + 1):
        yield row_index, dict(zip(header, row))

def add(gene, platform, assay, chrom, pos, ea, oa, rsid, logp, beta, se, location, original_rsid=None):
    if gene is None or any(x is None or str(x) in {"NA", "-", "N/A", ""} for x in [chrom, pos, logp, beta]):
        return
    g = locked[gene]
    chrom = str(chrom).removeprefix("chr")
    pos = int(pos)
    if chrom != g["chr_hg38"] or not int(g["gene_start_hg38"]) - 1_000_000 <= pos <= int(g["gene_end_hg38"]) + 1_000_000:
        return
    lp = float(logp)
    if not lp > cutoff or ea not in single_base or oa not in single_base or ea == oa:
        return
    f_value = ((float(beta) / float(se)) ** 2 if se is not None and float(se) > 0
               else NormalDist().inv_cdf(0.5 * 10 ** -lp) ** 2 if lp < 322 else None)
    if f_value is not None and f_value <= 10:
        return
    # At this P, a two-sided normal-equivalent F necessarily exceeds 10.
    rsid = rsid if rsid and str(rsid).startswith("rs") else ""
    x = dict(gene=gene, platform=platform, assay=assay, chr=chrom, pos=pos,
             effect_allele=ea, other_allele=oa, rsid=rsid, mlp=lp, beta=float(beta), se=se,
             f=f_value, f_lower_bound=NormalDist().inv_cdf(0.5 * 1e-300) ** 2 if f_value is None else None,
             f_method="beta_se" if se is not None else "normal_equivalent_from_marginal_p",
             source_row=location, original_variant=original_rsid or rsid)
    key = (platform, gene, assay, chrom, pos, *sorted((ea, oa)))
    if key not in candidates or (se is not None and candidates[key]["se"] is None):
        candidates[key] = x

decode = load_workbook(orig / "decode2.xlsx", read_only=True, data_only=True)
ukb = load_workbook(orig / "sun2.xlsx", read_only=True, data_only=True)
soma = {}
for i, r in excel_rows(decode, "ST01", 3):
    g = candidate_target(r["Gene"], r["UniProt"], r["Ensembl.Gene.ID"])
    if g:
        included = r["Includedinanalysis"] == "Yes"
        assays.append(dict(gene=g, platform="deCODE", assay=r["SeqId"], included=included,
                           source_row=f"ST01:{i}", original_gene=r["Gene"], accession=r["UniProt"]))
        if included:
            soma[r["SeqId"]] = g
olink = {}
for i, r in excel_rows(ukb, "ST3", 3):
    g = candidate_target(r["Genesymbol"], r["UniProt"])
    if g:
        assays.append(dict(gene=g, platform="UKB_PPP", assay=r["UKBPPPProteinID"], included=True,
                           source_row=f"ST3:{i}", original_gene=r["Genesymbol"], accession=r["UniProt"]))
        olink[r["UKBPPPProteinID"]] = g

for i, r in excel_rows(decode, "ST02", 3):
    g = soma.get(r["SeqId"])
    if not g:
        continue
    add(g, "deCODE", r["SeqId"], r["chr(var.)"], r["pos(var.)"], r["Amin"], r["Amaj"],
        r["variant"], r["-Log10(P)(unadj.)"], r["beta(unadj.)"], None, f"ST02:{i}", r["variant"])

for i, r in excel_rows(ukb, "ST9", 5):
    assay = r["UKBPPPProteinID"]
    g = olink.get(assay)
    if not g:
        continue
    _, _, a0, a1, _, _ = r["VariantID(CHROM:GENPOS(hg37):A0:A1:imp:v1)"].split(":")
    add(g, "UKB_PPP", assay, r["CHROM"], r["GENPOS(hg38)"], a1, a0, r["rsID"],
        r["log10(p)(discovery)"], r["BETA(discovery,wrt.A1)"], r["SE(discovery)"], f"ST9:{i}")

# Where an original participant-level assay summary is locally present, incorporate all
# qualifying cis rows. Disk identifiers identify published assay files and not endpoints.
roots = [Path("private_inputs/decode"), Path("private_inputs/downloads")]
full_audit = []
for root in roots:
    for path in sorted(root.glob("*.txt.gz")):
        match = re.match(r"(\d+_\d+)_", path.name)
        assay = match.group(1) if match else None
        gene = soma.get(assay)
        if not gene:
            continue
        g = locked[gene]
        low = int(g["gene_start_hg38"]) - 1_000_000
        high = int(g["gene_end_hg38"]) + 1_000_000
        chrom = "chr" + g["chr_hg38"]
        # Original deCODE files are position sorted by chromosome. Stop after the region.
        with gzip.open(path, "rt") as stream:
            records = csv.reader(stream, delimiter="\t")
            cols = next(records)
            assert cols[:10] == ["Chrom","Pos","Name","rsids","effectAllele","otherAllele","Beta","Pval","minus_log10_pval","SE"], cols
            in_chr = False
            n = 0
            for row in records:
                if row[0] != chrom:
                    if in_chr:
                        break
                    continue
                in_chr = True
                pos = int(row[1])
                if pos > high:
                    break
                if pos >= low:
                    n += 1
                    if float(row[8]) > cutoff:
                        add(gene, "deCODE", assay, row[0], pos, row[4], row[5], row[3],
                            row[8], row[6], row[9], path.name, row[2])
            assert n > 0, (assay, chrom)
            full_audit.append(dict(gene=gene, assay=assay, file=path.name, cis_rows=n))

pqtls = {r["gene"] for r in candidates.values()}
ens = {row["ensembl_id"]: g for g, row in locked.items()}
liver_egenes = {}
with gzip.open(work / "liver.egenes.gz", "rt") as stream:
    for row in csv.DictReader(stream, delimiter="\t"):
        g = ens.get(row["gene_id"].split(".")[0])
        if not g:
            continue
        liver_egenes[g] = row
        add(g, goal, row["gene_id"], row["chr"], row["variant_pos"], row["alt"], row["ref"],
            row["rs_id_dbSNP151_GRCh38p7"], as_logp(row["pval_nominal"]), row["slope"],
            row["slope_se"], "Liver.v8.egenes", row["variant_id"])
with gzip.open(work / "liver.signif.gz", "rt") as stream:
    for row in csv.DictReader(stream, delimiter="\t"):
        g = ens.get(row["gene_id"].split(".")[0])
        if not g or float(row["pval_nominal"]) >= 5e-8:
            continue
        chrom, pos, ref, alt, build = row["variant_id"].split("_")
        assert build == "b38"
        add(g, goal, row["gene_id"], chrom, pos, alt, ref, None, as_logp(row["pval_nominal"]),
            row["slope"], row["slope_se"], "Liver.v8.signif_variant_gene_pairs", row["variant_id"])
for gene in locked:
    e = liver_egenes.get(gene)
    if not e:
        gtex_status.append(dict(gene=gene, present=False, best_p="", qval="", nominal_dump_threshold="", best_variant=""))
    else:
        gtex_status.append(dict(gene=gene, present=True, best_p=e["pval_nominal"], qval=e["qval"],
                                nominal_dump_threshold=e["pval_nominal_threshold"], best_variant=e["variant_id"]))

def save(name, data):
    rows = list(data)
    if not rows:
        return
    with (work / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

save("candidates.csv", candidates.values())
save("assays.csv", assays)
save("eqtl_coverage.csv", gtex_status)
save("full_decode_coverage.csv", full_audit)
for platform in ["deCODE","UKB_PPP",goal]:
    v = [r for r in candidates.values() if r["platform"] == platform]
    a = [r for r in assays if r["platform"] == platform and r["included"]]
    print(platform, "assays", len(a), "assayed genes",len({r["gene"] for r in a}),
          "candidates",len(v),"candidate genes",len({r["gene"] for r in v}),flush=True)
print("union pQTL before LD",len(pqtls), "full",full_audit)
