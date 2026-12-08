import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

for folder in ('work','work/c1','work/freeze_coverage'):
    sys.path.insert(0,str(Path(folder).resolve()))
from fetch_ld import base, merge, eur
from get_remote_outcome import get_range, indexed_regions, bgzf_text
from bgzf_audit import interval_gaps, lines_continuous

ROOT = Path('work/fig4a_display')
CACHE = ROOT/'ranges'
INDEX = Path('work/ld/chr17.vcf.gz.tbi')
NAME = '1kGP_high_coverage_Illumina.chr17.filtered.SNV_INDEL_SV_phased_panel.vcf.gz'
URL = base + NAME
LO,HI = 65714658,66714385

def main():
    CACHE.mkdir(exist_ok=True)
    full = get_range([URL],CACHE,0,131072)
    header = next(x.split(b'\t') for x in bgzf_text(full).splitlines() if x.startswith(b'#CHROM\t'))
    selected=[i for i in range(9,len(header)) if header[i].decode() in eur]
    assert len(selected)==503 and {header[i].decode() for i in selected} == eur
    local=next(s.strip().split() for s in Path('work/ld/chr17.eur.vcf').open() if s.startswith('#CHROM'))
    assert [header[i].decode() for i in selected]==local[9:]
    positions={LO-500,HI+500,*range(LO-500,HI+501,8192)}
    spans=merge(indexed_regions(INDEX.read_bytes(),{'17':positions})[0])
    with ThreadPoolExecutor(max_workers=10) as pool:
        list(pool.map(lambda span:get_range([URL],CACHE,*span),spans))
        gaps=list(interval_gaps(spans,[URL],CACHE))
        list(pool.map(lambda span:get_range([URL],CACHE,*span),gaps))
    used=[]; before=after=None
    output=ROOT/'chr17_fig4a_eur503.vcf'
    with output.open('wb') as out:
        out.write(b'\t'.join(header[:9]+[header[i] for i in selected])+b'\n')
        for line in lines_continuous(spans,[URL],CACHE):
            if not line.startswith(b'chr17\t'):
                continue
            cols=line.split(b'\t')
            if len(cols)!=len(header):
                continue
            pos=int(cols[1])
            if pos<LO: before=pos
            elif pos>HI: after=pos; break
            else:
                out.write(b'\t'.join(cols[:9]+[cols[i] for i in selected])+b'\n')
                used.append(pos)
    assert before is not None and after is not None and used and min(used)<=66214462<=max(used)
    trace=dict(reference_file=NAME, url=URL, reference_panel='1000 Genomes NYGC 30× GRCh38, 20220422_3202; frozen 503 EUR sample list',
               rows=len(used), regional_start=LO,regional_end=HI,before=before,after=after,raw_spans=spans,
               supplemental_interblock_spans=gaps)
    (ROOT/'reference_receipt.json').write_text(json.dumps(trace,indent=2)+'\n')
    print(trace)

if __name__=='__main__':
    main()
