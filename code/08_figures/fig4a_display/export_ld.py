"""Export display-only EUR dosage r² for the exact frozen APOH plot variants."""
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np

from export_inputs import OUT, ROOT, LO, HI, read, write

SEQ_FILE=ROOT/'chr17_grch38_ucsc_sequence.json'
VCF=ROOT/'chr17_fig4a_eur503.vcf'
SENTINEL=(66214462,'A','C')
DNA=re.compile(r'^[ACGTN]+$')
DOSE={str(i):i for i in range(10)}


class GenomeSequence:
    def __init__(self):
        data=json.loads(SEQ_FILE.read_text())
        self.start=int(data['start'])+1
        self.bases=data['dna'].upper()
        assert data['genome']=='hg38' and data['chrom']=='chr17'
        assert self.start<=LO and self.start+len(self.bases)>HI

    def at(self,pos,n=1):
        start=pos-self.start
        return self.bases[start:start+n] if start>=0 else ''

    def normalize(self,pos,ref,alt):
        if ref==alt or not DNA.fullmatch(ref) or not DNA.fullmatch(alt) or self.at(pos,len(ref))!=ref:
            return None
        while ref[-1]==alt[-1]:
            if min(len(ref),len(alt))==1:
                prior=self.at(pos-1)
                if not prior:
                    break
                ref,alt=prior+ref,prior+alt
                pos-=1
            ref,alt=ref[:-1],alt[:-1]
        while min(len(ref),len(alt))>1 and ref[0]==alt[0]:
            ref,alt=ref[1:],alt[1:]
            pos+=1
        return pos,ref,alt


def index_reference(seq):
    exact=defaultdict(list)
    normal=defaultdict(list)
    rows={}
    with VCF.open() as stream:
        names=next(stream).rstrip('\n').split('\t')[9:]
        assert len(names)==len(set(names))==503
        cols=Path('work/ld/chr17.eur.vcf').open().readline().strip().split()
        assert cols[9:]==names
        for line in stream:
            fields=line.rstrip('\n').split('\t',9)
            pos=int(fields[1]); ref=fields[3]
            assert fields[0]=='chr17' and LO<=pos<=HI and fields[8]=='GT'
            for alt_index,alt in enumerate(fields[4].split(','),1):
                if not DNA.fullmatch(ref) or not DNA.fullmatch(alt):
                    continue
                key=(pos,ref,alt)
                assert key not in rows,key
                record=(fields[2],alt_index,fields[9])
                rows[key]=record
                exact[(pos,*sorted((ref,alt)))].append(key)
                canonical=seq.normalize(*key)
                if canonical is not None:
                    normal[canonical].append(key)
    return exact,normal,rows


def dose(r):
    key=str(r[1])
    def genotypes():
        for gt in r[2].split('\t'):
            fields=gt.replace('|','/').split('/')
            if '.' in fields or any(a not in DOSE for a in fields):
                yield np.nan
            elif len(fields)==1:
                yield 2*(fields[0]==key)
            else:
                assert len(fields)==2
                yield fields.count(key)
    result=np.fromiter(genotypes(),dtype=float)
    assert len(result)==503
    return result


def r_squared(anchor, x):
    match=np.isfinite(x)&np.isfinite(anchor)
    if match.sum()<3:
        return None
    x,y=x[match],anchor[match]
    if np.ptp(x)==0 or np.ptp(y)==0:
        return None
    return float(np.clip(np.corrcoef(x,y)[0,1]**2,0,1))


def known_ref_from_ukb(source, pos, first, second, seq):
    for r in source:
        if not r['track'].startswith('UKB'):
            continue
        native=r['native_id'].split(':')
        if len(native)<4:
            continue
        ref,alt=native[2:4]
        if {ref,alt}=={first,second} and seq.at(pos,len(ref))==ref:
            return pos,ref,alt
    return None


def pick_rsid(source,reference_id):
    ids={v for r in source for v in re.split(r'[,;|]',r['rsid']) if re.fullmatch(r'rs\d+',v)}
    refs={v for v in re.split(r'[,;|]',reference_id) if re.fullmatch(r'rs\d+',v)}
    if ids&refs:
        return sorted(ids&refs,key=lambda s:int(s[2:]))[0]
    return min(ids or refs,key=lambda s:int(s[2:]),default='')


def main():
    groups=defaultdict(list)
    for row in read(ROOT/'display_variant_keys.csv'):
        groups[(int(row['pos_grch38']),row['allele1'],row['allele2'])].append(row)
    assert len(groups)==12494
    seq=GenomeSequence()
    exact,normal,panel=index_reference(seq)
    panel_anchor=dose(panel[SENTINEL])
    with Path('work/ld/chr17.eur.vcf').open() as handle:
        fields=next(l.rstrip('\n').split('\t',9) for l in handle if l.startswith('chr17\t66214462\t') and l.split('\t')[3:5]==['A','C'])
    assert np.array_equal(dose((fields[2],1,fields[9])),panel_anchor,equal_nan=True)

    exported=[]; mapping=[]; summary=Counter()
    for key,source in sorted(groups.items()):
        pos,first,second=key
        represented=[cand for cand in ((pos,first,second),(pos,second,first)) if seq.at(pos,len(cand[1]))==cand[1]]
        known=known_ref_from_ukb(source,pos,first,second,seq)
        direct=exact.get(key,[])
        orientation=known or (represented[0] if len(represented)==1 else None)
        matched={}
        if len(direct)==1:
            variant=direct[0]
            matched[variant]=variant
            match_type='exact'
        elif len(direct)>1:
            matched={v:v for v in direct if v==orientation} if orientation else {v:v for v in direct}
            match_type='exact'
        else:
            for observed in [known] if known else represented:
                normalized=seq.normalize(*observed)
                if normalized:
                    for ref_key in normal.get(normalized,[]):
                        matched[ref_key]=observed
            match_type='sequence_normalized'
        if first==second:
            actual=None
            orientation=None
            r2=None
            rid=pick_rsid(source,'')
            status='identical_source_alleles'
            is_present=''
        elif len(matched)==1:
            actual,orientation=next(iter(matched.items()))
            r2=r_squared(panel_anchor,dose(panel[actual]))
            rid=pick_rsid(source,panel[actual][0])
            status=match_type if r2 is not None else 'in_panel_r2_undefined'
            is_present='TRUE'
        else:
            actual=None
            r2=None
            rid=pick_rsid(source,'')
            status=('ambiguous_reference_match' if matched else 'unresolved_grch38_alleles'
                    if not represented else 'no_matching_reference_variant')
            is_present='FALSE' if status=='no_matching_reference_variant' else ''
        ref,alt=orientation[1:] if orientation else ('','')
        summary[status]+=1
        summary['orientation_unresolved']+=not bool(ref)
        summary['rsid_unavailable']+=not bool(rid)
        rowid=len(exported)+1
        exported.append(dict(pos_grch38=pos,rsid=rid,ref=ref,alt=alt,
                             r2_with_rs1801689='' if r2 is None else r2,in_reference=is_present))
        for row in source:
            mapping.append(dict(plot_row=row['plot_row'],track=row['track'],pos_grch38=pos,
                                rsid_as_plotted=row['rsid'],allele1=row['allele1'],allele2=row['allele2'],
                                ld_csv_row=rowid,reference_match=status,
                                reference_pos_grch38=actual[0] if actual else ''))
    seen=[r for r in exported if r['pos_grch38']==SENTINEL[0] and r['rsid']=='rs1801689']
    assert len(seen)==1 and seen[0]['ref']=='A' and seen[0]['alt']=='C' and math.isclose(seen[0]['r2_with_rs1801689'],1)
    assert len(exported)==12494 and len(mapping)==21607
    assert all(r['r2_with_rs1801689']=='' for r in exported if r['in_reference']!='TRUE')
    assert all(0<=r['r2_with_rs1801689']<=1 for r in exported if r['r2_with_rs1801689']!='')
    write(OUT/'Fig4_ld_r2.csv',exported)
    write(OUT/'Fig4_ld_plot_row_map.csv',sorted(mapping,key=lambda r:int(r['plot_row'])))
    audit=dict(summary,ld_rows=len(exported),track_rows=len(mapping),reference_variants_with_sequence_alleles=len(panel),
               reference_vcf_sha256=hashlib.sha256(VCF.read_bytes()).hexdigest(),
               grch38_sequence_source='https://api.genome.ucsc.edu/getData/sequence?genome=hg38&chrom=chr17&start=65714657&end=66714535',
               grch38_sequence_sha256=hashlib.sha256(SEQ_FILE.read_bytes()).hexdigest())
    (ROOT/'ld_summary.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(audit)


if __name__=='__main__':
    main()
