import csv
import hashlib
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path("work/c1")
OUT = Path("outputs")
FROZEN = OUT / "c1_stage1_leads.csv"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
PALINDROMES = {frozenset(("A", "T")), frozenset(("C", "G"))}
NAMES = {"lv_mass": "GCST90797578", "hermes": "HERMES2_Pheno1_EUR", "finngen": "FinnGen_R12_I9_HEARTFAIL"}


def read(path, sep="\t"):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter=sep))


def chrom(s):
    v = s.removeprefix("chr").upper()
    return "X" if v == "23" else v


def finite(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def valid_freq(value):
    x = finite(value)
    return x if x is not None and 0 <= x <= 1 else None


def outcome(database):
    records = defaultdict(list)
    for x in read(ROOT / f"{database}_hits.tsv"):
        if database == "lv_mass":
            key = chrom(x["chromosome"]), int(x["base_pair_location"])
            fields = x["effect_allele"], x["other_allele"], x["beta"], x["standard_error"], x["effect_allele_frequency"], x["p_value"], x.get("rsid", ""), x.get("n", ""), ""
        elif database == "hermes":
            key = chrom(x["chr"]), int(x["pos_b37"])
            fields = x["A1"], x["A2"], x["A1_beta"], x["se"], x["A1_freq"], x["pval"], x["rsID"], x["N_total"], x["N_case"]
        else:
            key = chrom(x["#chrom"]), int(x["pos"])
            fields = x["alt"], x["ref"], x["beta"], x["sebeta"], x["af_alt"], x["pval"], x["rsids"], "", ""
        records[key].append(dict(zip(("ea", "oa", "beta", "se", "eaf", "p", "rsid", "n", "ncase"), fields)))
    return records


def extra_reference_frequency(r):
    """P8 full-cis manifests can lack EAF when the source reports only MAF."""
    gene_chrom, pos = r["chr_hg38"], r["pos_hg38"]
    key = (r["ref_hg38"], r["alt_hg38"])
    candidates = [Path("work/p3/p8_ld") / f"chr{gene_chrom}.eur.vcf",
                  Path("work/p3/ld") / f"chr{gene_chrom}.eur.vcf", Path("work/ld") / f"chr{gene_chrom}.eur.vcf"]
    recovered = []
    for path in candidates:
        if not path.is_file():
            continue
        with path.open() as stream:
            header = next(stream).rstrip().split("\t")
            assert len(header[9:]) == 503
            for line in stream:
                cells = line.rstrip().split("\t")
                if len(cells) != len(header) or cells[1] != pos or tuple(cells[3:5]) != key:
                    continue
                gt = [g.split(":", 1)[0] for g in cells[9:] if "." not in g.split(":", 1)[0]]
                alt = sum(g.count("1") if len(g) > 1 else 2*int(g) for g in gt)
                fraction = alt/(2*len(gt))
                recovered.append(fraction if r["effect_allele"] == r["alt_hg38"] else 1-fraction)
    assert len(set(recovered)) <= 1
    return recovered[0] if recovered else None


def exposure_freq(r):
    freq = valid_freq(r["exposure_effect_allele_frequency"])
    if freq is not None:
        return freq, "reported_exposure_eaf"
    freq = valid_freq(r["reference_eur_effect_allele_frequency"])
    if freq is None and frozenset((r["effect_allele"], r["other_allele"])) in PALINDROMES:
        freq = extra_reference_frequency(r)
    return freq, "503_EUR_reference" if freq is not None else ""


def evaluate(r, opts, ea, oa, freq):
    if not opts:
        return "outcome_position_missing", []
    pal = frozenset((ea, oa)) in PALINDROMES
    accepted = []
    possible = []
    for x in opts:
        pair = (x["ea"].upper(), x["oa"].upper())
        strand = "forward"
        if pair not in ((ea, oa), (oa, ea)):
            if pal or tuple(a.translate(COMPLEMENT) for a in pair) not in ((ea, oa), (oa, ea)):
                continue
            pair = tuple(a.translate(COMPLEMENT) for a in pair)
            strand = "reverse_complement"
        sign = 1 if pair == (ea, oa) else -1
        af = valid_freq(x["eaf"])
        by, sy = finite(x["beta"]), finite(x["se"])
        if by is None or sy is None or sy <= 0:
            possible.append("outcome_effect_or_se_invalid")
            continue
        if pal:
            if af is None or freq is None:
                possible.append("palindrome_frequency_missing")
                continue
            direct, flip = abs(freq-af), abs(freq-(1-af))
            if min(abs(freq-0.5), abs(af-0.5)) < 0.08 or min(direct, flip) > 0.15 or abs(direct-flip) < 0.10:
                possible.append("palindrome_frequency_ambiguous")
                continue
            if (1 if direct < flip else -1) != sign:
                possible.append("palindrome_frequency_conflict")
                continue
        accepted.append((x, sign, strand, by, sy, af))
    if len(accepted) == 1:
        return "retained", accepted
    if len(accepted) > 1:
        return "multiple_matching_outcome_rows", []
    return "|".join(sorted(set(possible))) if possible else "allele_mismatch", []


def harmonize(leads, database, mapping):
    hit = outcome(database)
    for r, (freq, freq_source) in leads:
        row = dict(r)
        source_chr, source_pos, chain = r["chr_hg38"], r["pos_hg38"], "+"
        map_status = "native_grch38"
        if database == "hermes":
            m = mapping[r["gene"]]
            source_chr, source_pos, chain, map_status = (m[k] for k in ("chr_b37", "pos_b37", "chain_strand", "status"))
        ea, oa = r["effect_allele"], r["other_allele"]
        if chain == "-":
            ea, oa = ea.translate(COMPLEMENT), oa.translate(COMPLEMENT)
        opts = hit[(chrom(source_chr), int(source_pos))] if source_chr and source_pos else []
        if database == "hermes" and map_status != "unique":
            status, accepted = "liftover_" + map_status, []
        else:
            status, accepted = evaluate(r, opts, ea, oa, freq)
        row.update(outcome=database, outcome_id=NAMES[database], outcome_build="GRCh37" if database == "hermes" else "GRCh38",
                   query_chr=source_chr, query_pos=source_pos, coordinate_status=map_status, liftover_strand=chain,
                   effect_allele_on_outcome_build=ea, other_allele_on_outcome_build=oa,
                   exposure_eaf_used=freq if freq is not None else "", exposure_eaf_source=freq_source,
                   outcome_rows_at_position=len(opts), outcome_pairs_at_position="|".join(sorted({f"{x['ea']}/{x['oa']}" for x in opts})),
                   harmonization=status, outcome_rsid="", outcome_ea_raw="", outcome_oa_raw="", outcome_eaf_raw="",
                   beta_outcome_raw="", beta_outcome_aligned="", se_outcome="", original_outcome_p="",
                   outcome_n="", outcome_n_cases="", outcome_strand_handling="", outcome_eaf_aligned="")
        if accepted:
            x, sign, strand, by, sy, af = accepted[0]
            row.update(outcome_rsid=x["rsid"], outcome_ea_raw=x["ea"], outcome_oa_raw=x["oa"],
                       outcome_eaf_raw=x["eaf"], beta_outcome_raw=by, beta_outcome_aligned=by*sign, se_outcome=sy,
                       original_outcome_p=x["p"], outcome_n=x["n"], outcome_n_cases=x["ncase"],
                       outcome_strand_handling=strand, outcome_eaf_aligned=(af if sign == 1 else 1-af) if af is not None else "")
        yield row


if __name__ == "__main__":
    assert hashlib.sha256(FROZEN.read_bytes()).hexdigest() == "cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030"
    lock = read(FROZEN, ",")
    assert len(lock) == len({x["gene"] for x in lock}) == 117
    mapping = {x["gene"]: x for x in read(ROOT / "hermes_mapping.tsv")}
    with_freq = [(r, exposure_freq(r)) for r in lock]
    rows = [r for name in NAMES for r in harmonize(with_freq, name, mapping)]
    assert len(rows) == 351
    with (OUT / "c1_stage1_harmonization.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
