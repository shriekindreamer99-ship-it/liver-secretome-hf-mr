"""Query indexed frozen outcomes for the presorted proxy candidates."""
import csv
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0,str(Path('work/c1').resolve()))
from get_remote_outcome import OUTCOMES,bgzf_text,chrom_name,get_range,indexed_regions,merge_nearby
from harmonize import COMPLEMENT, PALINDROMES, evaluate
from proxy_reference import OUT,ROOT,prepare,read,write
from bgzf_audit import lines_continuous

LABEL='冻结后覆盖补充'
NAME={'LV mass':'lv_mass','HERMES2 HF':'hermes'}


def requests_for_outcomes():
    missing,_,_=prepare()
    ref=read(ROOT/'proxy_reference_audit.csv')
    assert len(ref)==21
    candidates=read(ROOT/'proxy_candidates_frozen.csv')
    genes=defaultdict(list)
    for r in candidates:
        genes[r['gene']].append(r)
    rows=[dict(row,outcome=NAME[m['outcome_label']]) for m in missing for row in genes[m['gene']]]
    write(ROOT/'proxy_outcome_requests.csv',rows)


def lv():
    sites=defaultdict(set)
    for r in read(ROOT/'proxy_outcome_requests.csv'):
        if r['outcome']=='lv_mass':sites[r['chrom']].add(int(r['pos_grch38']))
    origins,index=OUTCOMES['lv_mass']
    folder=ROOT/'lv_mass_ranges'; folder.mkdir(exist_ok=True)
    header=bgzf_text(get_range(origins,folder,0,65536)).splitlines()[0]
    cols=header.split(b'\t')
    index_bytes=index.read_bytes()
    groups=[]
    for chrom,positions in sorted(sites.items()):
        # Request small enclosing intervals so an absent site can be verified by bracketing records.
        clusters=[]
        for pos in sorted(positions):
            if clusters and pos-clusters[-1][-1]<=32000:
                clusters[-1].append(pos)
            else:
                clusters.append([pos])
        groups.extend((chrom,cluster) for cluster in clusters)
    def get(group):
        chrom,cluster=group
        low, high=cluster[0]-8000, cluster[-1]+8000
        points={low,high,*range(low,high+1,8192)}
        spans,ci,pi,coverage=indexed_regions(index_bytes,{chrom:points})
        assert cols[ci]==b'chromosome' and cols[pi]==b'base_pair_location'
        if not coverage:
            return set(), [dict(chrom=chrom,pos_grch38=p,lookup_status='chromosome_absent_in_summary') for p in cluster]
        assert spans
        rows=set(); seen=[]; target=set(cluster)
        for line in lines_continuous(merge_nearby(spans),origins,folder):
            x=line.split(b'\t')
            if len(x)!=len(cols) or not x[pi].isdigit() or chrom_name(x[ci].decode())!=chrom:
                continue
            p=int(x[pi]); seen.append(p)
            if p in target:rows.add(line)
        assert min(seen)<=cluster[0] and max(seen)>=cluster[-1],(chrom,cluster[0],cluster[-1],min(seen),max(seen))
        return rows,[dict(chrom=chrom,pos_grch38=p,lookup_status='queried_contiguous') for p in cluster]
    with ThreadPoolExecutor(max_workers=10) as pool:
        fetched=list(pool.map(get,groups))
    matched=set.union(set(),*(r for r,_ in fetched))
    write(ROOT/'proxy_lv_mass_lookup.csv',[r for _,ledger in fetched for r in ledger])
    (ROOT/'proxy_lv_mass_hits.tsv').write_bytes(b'\n'.join([header,*sorted(matched)])+b'\n')
    print('LV mass,',sum(map(len,sites.values())),'requested sites,',len(matched),'raw rows')


def tsv(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))


def endpoint_index(db):
    rows=defaultdict(list)
    for r in tsv(ROOT/f'proxy_{db}_hits.tsv'):
        if db=='lv_mass':
            chrom, p, ea, oa, beta, se, eaf, pv, rs, n=(r[k] for k in ('chromosome','base_pair_location',
                'effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rsid','n'))
        else:
            chrom,p,ea,oa,beta,se,eaf,pv,rs,n=(r[k] for k in ('chr','pos_b37','A1','A2','A1_beta','se','A1_freq','pval','rsID','N_total'))
        rows[(chrom_name(chrom),int(p))].append(dict(ea=ea,oa=oa,beta=beta,se=se,eaf=eaf,p=pv,rsid=rs,n=n))
    return rows


def assess(c, catalogue, build_map,lv_lookup=None):
    native_chrom, native_pos=c['chrom'],c['pos_grch38']
    ref,alt=c['ref'],c['alt']
    chain='+'
    if c['outcome']=='lv_mass' and lv_lookup is not None and lv_lookup[(native_chrom,native_pos)]!='queried_contiguous':
        return dict(c,candidate_status=lv_lookup[(native_chrom,native_pos)])
    if c['outcome']=='hermes':
        map_=build_map[(native_chrom,native_pos)]
        if map_['mapping_status']!='mapped':
            return dict(c,candidate_status=map_['mapping_status'])
        native_chrom,native_pos,chain=map_['native_chrom'],map_['native_pos'],map_['chain_strand']
        if chain=='-':ref,alt=ref.translate(COMPLEMENT),alt.translate(COMPLEMENT)
    scope=dict(c,outcome_query_chr=native_chrom,outcome_query_pos=native_pos,
               outcome_chain_strand=chain,expected_native_ref=ref,expected_native_alt=alt)
    rows=catalogue.get((chrom_name(native_chrom),int(native_pos)),[])
    assert frozenset((ref,alt)) not in PALINDROMES
    status, matched = evaluate(None, rows, alt, ref, None)
    if status != 'retained':
        return dict(scope,candidate_status=status)
    [(r, sign, strand, beta, se, _)] = matched
    return dict(scope,candidate_status='matched',outcome_snp_id=r['rsid'],outcome_ea_native=r['ea'],
                outcome_oa_native=r['oa'],outcome_strand_handling=strand,
                outcome_beta_proxy_alt=sign*beta,outcome_se=se,outcome_n=r['n'],outcome_p=r['p'])


def complete():
    missing,_,leads=prepare()
    audit={r['gene']:r for r in read(ROOT/'proxy_reference_audit.csv')}
    disease={db:endpoint_index(db) for db in NAME.values()}
    build={(r['chrom'],r['pos_grch38']):r for r in tsv(ROOT/'proxy_hermes_coordinates.tsv')}
    lv_lookup={(r['chrom'],r['pos_grch38']):r['lookup_status'] for r in read(ROOT/'proxy_lv_mass_lookup.csv')}
    full=[assess(r,disease[r['outcome']],build,lv_lookup) for r in read(ROOT/'proxy_outcome_requests.csv')]
    groups=defaultdict(list)
    for r in full:groups[(r['gene'],r['outcome'])].append(r)
    by_status={ 'complete':'未找到满足条件的代理 SNP','frozen_lead_absent':'欧洲 LD 参考缺冻结 lead',
                'frozen_lead_monomorphic':'欧洲 LD 参考冻结 lead 无变异'}
    results=[]
    for m in missing:
        gene=m['gene']; ep=NAME[m['outcome_label']]; ref=audit[gene]; lead=leads[gene]
        rows=sorted(groups[gene,ep],key=lambda x:int(x['eur_rank']))
        retained=[r for r in rows if r['candidate_status']=='matched']
        n=len(rows)
        assert n==int(ref['qualifying_candidates'])
        status=('覆盖已修复' if retained else '合格代理未在结局匹配' if rows else by_status[ref['reference_status']])
        for r in rows:r['selected']=bool(retained and r is retained[0]); r['stage']=LABEL
        record=dict(stage=LABEL,gene=gene,platform=m['platform'],assay=m['assay'],outcome=m['outcome'],
                    frozen_lead=m['lead_snp'],frozen_chrom=lead['chr_hg38'],frozen_pos_grch38=lead['pos_hg38'],
                    frozen_failure=m['frozen_harmonization_status'],cis_start_grch38=ref['cis_start_grch38'],
                    cis_end_grch38=ref['cis_end_grch38'],regional_biallelic_snvs=ref['regional_biallelic_snvs'],
                    n_ref_proxy_candidates=n,n_outcome_matching_proxy=len(retained),coverage_status=status)
        keys=('proxy_rsid','pos_grch38','ref','alt','r2','r_lead_effect_to_proxy_ALT','n_EUR','lead_effect_af','proxy_alt_af','eur_rank',
              'outcome_query_chr','outcome_query_pos','outcome_snp_id','outcome_strand_handling','outcome_beta_proxy_alt','outcome_se','outcome_n')
        record.update({k:retained[0][k] if retained else '' for k in keys})
        results.append(record)
    fields=list(dict.fromkeys(k for r in full for k in r))
    write(ROOT/'proxy_candidate_trace.csv',full,fields)
    write(OUT/'proxy_coverage_postfreeze.csv',results)
    print('coverage',sum(r['coverage_status']=='覆盖已修复' for r in results),len(results),flush=True)


if __name__=='__main__':
    {'prepare':requests_for_outcomes,'lv':lv,'complete':complete}[sys.argv[1]]()
