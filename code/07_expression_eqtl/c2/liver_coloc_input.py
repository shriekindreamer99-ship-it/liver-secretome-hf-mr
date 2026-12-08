import csv
import gzip
import math
import sys
from collections import defaultdict

from prepare_cis_mr import P3, ROOT, TARGETS, pair_key, read, write


def retain_exposure(path):
    with gzip.open(path,"rt") as stream:
        rows = defaultdict(list)
        for r in csv.DictReader(stream,delimiter="\t"):
            key = pair_key(r["pos_hg38"],r["effect_allele"],r["other_allele"])
            if key:
                rows[key].append(r)
    return rows


def run(gene):
    chrom, assays, _ = TARGETS[gene]
    stem = gene.lower()
    liver = read(ROOT/f"{stem}_gtex_liver.tsv","\t")
    audit = ROOT.parent.parent/"outputs/c2_liver_eqtl_audit.csv"
    if not audit.exists():
        audit = ROOT.parent.parent/"outputs/c2_batch1_liver_eqtl.csv"
    prior = next((r for r in read(audit) if r["gene"]==gene),None)
    if prior and prior["liver_same_snp_p"]:
        identity = prior["pqtl_lead_grch38"].removesuffix("_b38")
        frozen = [r for r in liver if r["variant"]==identity]
        if frozen:
            assert len(frozen)==1 and math.isclose(float(frozen[0]["pvalue"]),float(prior["liver_same_snp_p"]),rel_tol=.005)
    all_data = []
    lead_path = ROOT/f"{stem}_leads.csv"
    leads = read(lead_path if lead_path.is_file() else ROOT/f"{stem}_exposure_coloc_centers.csv")
    for platform, assay in assays.items():
        exposure = retain_exposure(P3/"cis"/f"{platform}__{assay}.tsv.gz")
        center = int(next(row["pos"] for row in leads if row["platform"]==platform))
        common = defaultdict(list)
        for e in liver:
            pos = int(e["position"])
            if abs(pos-center)>500000 or e["type"]!="SNP":
                continue
            key = pair_key(pos,e["ref"],e["alt"])
            if key is None or len(exposure[key])!=1:
                continue
            p = exposure[key][0]
            try:
                bx, sx, px = map(float,(p["beta"],p["se"],p["source_frequency"]))
                be, se, pe = map(float,(e["beta"],e["se"],e["maf"]))
            except ValueError:
                continue
            if not (all(math.isfinite(a) for a in (bx,sx,px,be,se,pe)) and sx>0 and se>0 and 0<px<1 and 0<pe<1):
                continue
            direction = 1 if p["effect_allele"]==e["alt"] else -1
            common[key].append(dict(platform=platform,assay=assay,center=center,snp=f"{chrom}:{pos}:{key[1]}:{key[2]}",
                                    eqtl_rsid=e["rsid"],ea=p["effect_allele"],oa=p["other_allele"],
                                    bx=bx,sx=sx,maf_x=min(px,1-px),n_x=p["n"],
                                    be=direction*be,se=se,maf_e=min(pe,1-pe),n_e=int(e["an"])//2))
        all_data.extend(rows[0] for rows in common.values() if len(rows)==1)
        if not any(r["platform"]==platform for r in all_data):
            all_data.append(dict(platform=platform,assay=assay,center=center,snp="",eqtl_rsid="",ea="",oa="",
                                 bx="",sx="",maf_x="",n_x="",be="",se="",maf_e="",n_e=""))
    write(ROOT/f"{stem}_liver_coloc_input.csv",all_data)


if __name__=="__main__":
    run(sys.argv[1])
