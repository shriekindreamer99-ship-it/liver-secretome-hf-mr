import csv
import gzip
import hashlib
import io
import json
import math
import re
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from collect_p3_inputs import ASSAYS, GENES, SOURCES, WORK


def typed_rows(stream, platform, chrom):
    if platform == "deCODE":
        header = next(stream).rstrip().split("\t")
        prefix = f"chr{chrom}\t"
        records = (dict(zip(header, line.rstrip("\n").split("\t"), strict=True))
                   for line in stream if line.startswith(prefix))
        required = "Chrom Pos Name rsids effectAllele otherAllele Beta Pval minus_log10_pval SE N ImpMAF".split()
    else:
        header = next(stream).split()
        records = (dict(zip(header, line.split(), strict=True)) for line in stream)
        required = "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE LOG10P".split()
    assert set(required) <= set(header)
    for row in records:
        if platform == "deCODE":
            yield (row["Chrom"].removeprefix("chr"), int(row["Pos"]), row["Name"], row["rsids"],
                   row["effectAllele"], row["otherAllele"], row["Beta"], row["SE"],
                   row["ImpMAF"], row["N"], row["Pval"], row["minus_log10_pval"])
        elif row["TEST"] == "ADD":
            yield (row["CHROM"], int(row["GENPOS"]), row["ID"], "", row["ALLELE1"],
                   row["ALLELE0"], row["BETA"], row["SE"], row["A1FREQ"], row["N"], "", row["LOG10P"])


def inspect_region(stream, gene, platform, assay, extra_regional_bp=0):
    bounds = GENES[gene]
    chrom = bounds["chr_hg38"]
    instrument_low = max(1, int(bounds["gene_start_hg38"]) - 1_000_000)
    instrument_high = int(bounds["gene_end_hg38"]) + 1_000_000
    low = max(1, instrument_low - extra_regional_bp)
    high = instrument_high + extra_regional_bp
    chromosome_end = bounds.get("chr_length_hg38")
    if chromosome_end is not None:
        high = min(high, chromosome_end)
        instrument_high = min(instrument_high, chromosome_end)
    leading = trailing = None
    count = 0
    previous = 0
    bad = dict.fromkeys(("beta", "se", "maf", "n", "neg_log10_p"), 0)
    seen = set()
    eligible = {}
    records = typed_rows(stream, platform, chrom)
    raw_path = WORK / "cis" / f'{platform}__{assay.replace(":", "_")}.tsv.gz'
    tmp = raw_path.with_suffix(".tmp")
    with gzip.open(tmp, "wt", newline="") as destination:
        writer = csv.writer(destination, delimiter="\t")
        writer.writerow(["chr", "pos_hg38", "native_id", "rsid", "effect_allele", "other_allele",
                         "beta", "se", "source_frequency", "n", "p_native", "neg_log10_p"])
        for row in records:
            c, pos, native_id, rsid, ea, oa, beta, se, frequency, n, p, lp = row
            if c != chrom:
                if trailing is not None:
                    continue
                assert previous == 0, (gene, assay, c, "region fails to bracket requested interval")
                continue
            assert pos >= previous, (gene, assay, pos, previous)
            previous = pos
            if pos < low:
                leading = pos
                continue
            if pos > high:
                if trailing is None:
                    trailing = pos
                if extra_regional_bp:
                    break
                continue
            writer.writerow(row)
            count += 1
            for key, value, valid in [
                ("beta", beta, lambda x: math.isfinite(x)),
                ("se", se, lambda x: math.isfinite(x) and x > 0),
                ("maf", frequency, lambda x: math.isfinite(x) and 0 <= x <= 1),
                ("n", n, lambda x: math.isfinite(x) and x > 0 and x.is_integer()),
                ("neg_log10_p", lp, lambda x: x >= 0),
            ]:
                try:
                    ok = valid(float(value))
                except ValueError:
                    ok = False
                bad[key] += int(not ok)
            key = pos, *sorted((ea, oa))
            if not instrument_low <= pos <= instrument_high:
                continue
            if lp in {"NA", "NaN", "", "."} or ea == oa or ea not in "ACGT" or oa not in "ACGT":
                continue
            if len(ea) != 1 or len(oa) != 1 or float(lp) <= -math.log10(5e-8):
                continue
            effect, stderr = float(beta), float(se)
            if not math.isfinite(effect) or not math.isfinite(stderr) or stderr <= 0:
                continue
            f_value = (effect / stderr) ** 2
            if f_value <= 10:
                continue
            assert key not in seen, (gene, assay, key, "duplicate eligible alleles")
            seen.add(key)
            freq = float(frequency)
            assert 0 <= freq <= 1
            if platform == "deCODE":
                assert freq <= 0.5, (gene, pos, freq, "ImpMAF")
            eligible[key] = dict(gene=gene, platform=platform, assay=assay, chr=chrom, pos=pos,
                                 native_id=native_id, rsid=rsid if rsid.startswith("rs") else "",
                                 effect_allele=ea, other_allele=oa, beta=effect, se=stderr, n=int(n),
                                 maf=min(freq, 1-freq), eaf=freq if platform == "UKB_PPP" else "",
                                 mlp=float(lp), f=f_value)
    reaches_chromosome_end = chromosome_end == high and trailing is None
    assert leading is not None and (trailing is not None or reaches_chromosome_end) and count > 0, (gene, assay, leading, trailing, count)
    tmp.replace(raw_path)
    metadata = dict(gene=gene, platform=platform, assay=assay, chr=chrom, low=low, high=high,
                    leading=leading, trailing=trailing, cis_rows=count, candidates=len(eligible), missing=bad,
                    instrument_low=instrument_low, instrument_high=instrument_high,
                    raw_path=str(raw_path), frequency_field="ImpMAF" if platform == "deCODE" else "min(A1FREQ, 1-A1FREQ)")
    if chromosome_end is not None:
        metadata["reaches_chromosome_end"] = reaches_chromosome_end
    return metadata, list(eligible.values())


def extract(source, extra_regional_bp=0):
    gene, platform, assay, path = source
    if platform == "deCODE":
        with gzip.open(path, "rt") as stream:
            metadata, candidates = inspect_region(stream, gene, platform, assay, extra_regional_bp)
        member = ""
    else:
        with tarfile.open(path, "r:") as archive:
            matches = [name for name in archive.getnames() if re.fullmatch(
                rf"[^/]+/discovery_chr{GENES[gene]['chr_hg38']}_{re.escape(assay)}:[^/]+\.gz", name)]
            assert len(matches) == 1, (path, matches)
            member = matches[0]
            with archive.extractfile(member) as raw, gzip.GzipFile(fileobj=raw) as gz, io.TextIOWrapper(gz) as stream:
                metadata, candidates = inspect_region(stream, gene, platform, assay, extra_regional_bp)
    with path.open("rb") as source_file:
        checksum = hashlib.file_digest(source_file, "sha256").hexdigest()
    metadata.update(source=str(path), source_archive_member=member, size=path.stat().st_size, sha256=checksum)
    print(gene, platform, assay, metadata["cis_rows"], len(candidates), metadata["missing"], flush=True)
    return metadata, candidates


if __name__ == "__main__":
    (WORK / "cis").mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        outputs = list(pool.map(extract, SOURCES))
    metadata = [m for m, _ in outputs]
    variants = [variant for _, rows in outputs for variant in rows]
    assert len(metadata) == len(SOURCES) and variants
    (WORK / "extract_audit.json").write_text(json.dumps(metadata, indent=2) + "\n")
    with (WORK / "eligible.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(variants[0]))
        writer.writeheader()
        writer.writerows(variants)
