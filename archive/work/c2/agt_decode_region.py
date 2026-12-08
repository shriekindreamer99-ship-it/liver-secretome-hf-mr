import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path("work/c2")
sys.path.insert(0, str(Path("work").resolve()))
sys.path.insert(0, str(Path("work/p3").resolve()))
import fetch_ld
from extract_cis import inspect_region

CHROM = "1"
HIGH = 231745576
NAME = "3484_60_AGT_Angiotensinogen.txt.gz"
PARTIAL = ROOT/"targeted_transfer"/(NAME+".part")


def bounded_chr1(stream, sequence_hash):
    for line in stream:
        assert line.endswith("\n")
        sequence_hash.update(line.encode("ascii"))
        yield line
        if line.startswith("chr1\t") and int(line.split("\t",2)[1]) > HIGH:
            return
    raise ValueError("Transfer does not cover the requested right boundary")


if __name__ == "__main__":
    full = Path("work/p3/raw")/NAME
    chosen = full if full.exists() else PARTIAL
    checksum = hashlib.sha256()
    with gzip.open(chosen,"rt") as f:
        metadata, eligible = inspect_region(bounded_chr1(f,checksum),"AGT","deCODE","3484_60")
    assert metadata["high"] == HIGH
    metadata.update(transfer=str(chosen), bytes_at_extraction=chosen.stat().st_size,
                    ascii_from_header_through_right_flank_sha256=checksum.hexdigest(),
                    integrity="official_https_left_and_right_bracket_present_whole_archive_unverified"
                              if chosen==PARTIAL else "official_verified_complete_archive")
    with open("outputs/c1_stage1_leads.csv") as f:
        frozen = next(x for x in csv.DictReader(f) if x["gene"]=="AGT")
    prior = [x for x in eligible if x["rsid"]==frozen["lead_snp"] and
             x["effect_allele"]==frozen["effect_allele"] and int(x["pos"])==int(frozen["pos_hg38"])]
    assert len(prior)==1 and abs(float(prior[0]["beta"])-float(frozen["exposure_beta"]))<.005
    print(metadata, flush=True)
    (ROOT/"agt_decode_region.json").write_text(json.dumps(metadata,indent=2)+"\n")
    with (ROOT/"agt_eligible.csv").open("w",newline="") as f:
        out=csv.DictWriter(f,list(eligible[0]))
        out.writeheader()
        out.writerows(eligible)
    ld=Path("work/p3/ld")
    fetch_ld.ld=ld
    index="chr1.vcf.gz.tbi"
    if not (ld/index).exists():
        (ld/index).symlink_to((Path("work/ld")/index).resolve())
    if not (ld/"chr1.eur.vcf").exists():
        fetch_ld.fetch_chrom((CHROM, {int(x["pos"]) for x in eligible}))
