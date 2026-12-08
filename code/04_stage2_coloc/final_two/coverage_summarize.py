from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import sys
from pathlib import Path

from scipy.special import log_ndtr

from coverage_inputs import GENES, ROOT, read, write
sys.path.insert(0,str(Path('work/c1').resolve()))
from get_remote_outcome import OUTCOMES, bgzf_text, get_range, indexed_regions, merge_nearby
from harmonize import COMPLEMENT, evaluate, valid_freq

OUT=Path('outputs/final_two')
PUB={'APOC3':(1,1.19,1.11,1.28,.99),'ITIH4':(2,1.13,1.07,1.17,.97),'APOH':(2,.96,.94,.98,.89)}


def finn_sites(inputs):
    origins,index=OUTCOMES['finngen']; binary=index.read_bytes()
    checksum=hashlib.sha256(binary).hexdigest()
    apohaudit=json.loads(Path('work/c2/apoh_finngen_region.json').read_text())
    assert checksum==apohaudit['index_sha256']
    left,right=apohaudit['interval']
    requested=defaultdict(set)
    for r in inputs:
        p=int(r['pos38'])
        if r['chr38']=='17' and left<=p<=right:
            continue
        requested[r['chr38']].add(p)
    ranges,cc,pc,coverage=indexed_regions(binary,requested)
    assert len(coverage)==sum(len(x) for x in requested.values()) and min(coverage.values())>0
    root=ROOT/'finngen_ranges'; root.mkdir(exist_ok=True)
    hits=set(); targets={(c.encode(),str(p).encode()) for c,ps in requested.items() for p in ps}
    previous=Path('work/c1/cache/finngen')
    h=bgzf_text(get_range(origins,previous,0,65536)).splitlines()[0]
    cols=h.decode().split('\t'); assert cols[cc]=='#chrom' and cols[pc]=='pos'
    spans=merge_nearby(ranges)
    def collect(pair):
        cache=previous if (previous/f'{pair[0]}-{pair[1]}.bgzf').exists() else root
        raw=get_range(origins,cache,*pair)
        found=set()
        for line in bgzf_text(raw).splitlines():
            fields=line.split(b'\t')
            if len(fields)==len(cols) and (fields[cc],fields[pc]) in targets:
                found.add(line)
        return found,hashlib.sha256(raw).hexdigest()
    with ThreadPoolExecutor(max_workers=8) as pool:
        receipts=[]
        for span,(found,sha) in zip(spans,pool.map(collect,spans)):
            receipts.append({'byte_range':list(span),'sha256':sha}); hits.update(found)
    output=ROOT/'finngen_target_sites.tsv'; output.write_bytes(b'\n'.join([h,*sorted(hits)])+b'\n')
    (OUT/'finngen_coverage_source.json').write_text(json.dumps(dict(source=origins[0],index_sha256=checksum,query_count=len(targets),
                                                                  accession='FinnGen R12 I9_HEARTFAIL',ranges=receipts,
                                                                  archived_APOH_region_hr37_or_38='GRCh38',archived_APOH_interval=[left,right]),indent=2)+'\n')
    return output


def outcome_records(files,hermes):
    d=defaultdict(list)
    for file in files:
        for r in read(file,'\t'):
            if hermes:
                k=r['chr'].removeprefix('chr'),r['pos_b37']
                y=dict(ea=r['A1'],oa=r['A2'],beta=r['A1_beta'],se=r['se'],eaf=r['A1_freq'],rsid=r['rsID'],p=r['pval'],n=r['N_total'])
            else:
                k=r['#chrom'].removeprefix('chr'),r['pos']
                y=dict(ea=r['alt'],oa=r['ref'],beta=r['beta'],se=r['sebeta'],eaf=r['af_alt'],rsid=r['rsids'],p=r['pval'],n='500348 (release max)')
            if y not in d[k]: d[k].append(y)
    return d


def inspect(inputs,mapping,group,db,leads):
    matched_rows=[]
    originals={}
    for r in sorted(inputs,key=lambda r:r['role']!='frozen_lead'):
        ea,oa=r['ea'],r['oa']; target=(r['chr38'],r['pos38']); mapped=mapping[target]; state='native_GRCh38'
        if group=='HERMES2 HF':
            state=mapped['status']; target=mapped['chr37'],mapped['pos37']
            if mapped['strand']=='-': ea,oa=ea.translate(COMPLEMENT),oa.translate(COMPLEMENT)
        options=db[target]
        match_rsid=lambda hit: bool(r['rsid'] and r['rsid'] in hit['rsid'].replace(';',',').split(','))
        pair={ea,oa}
        pair_matches=[o for o in options if pair=={o['ea'],o['oa']} or pair=={o['ea'].translate(COMPLEMENT),o['oa'].translate(COMPLEMENT)}]
        id_matches=[o for o in options if match_rsid(o)]
        if r['role']=='Fenland_original':
            hits=[]
            if pair_matches:
                status='published_pair_present_no_Fenland_weights'
            elif not ea and id_matches:
                status='published_rsid_present_original_alleles_unverified'
            elif not options:
                status='outcome_position_missing'
            else:
                status='published_pair_or_rsid_unverified_at_position'
        else:
            status,hits=evaluate(r,options,ea,oa,valid_freq(r['eaf']))
        if state=='no_or_multiple_mappings':status='liftover_no_unique_roundtrip';hits=[]
        if r['role']=='frozen_lead':originals[r['gene']]=status
        extra=dict(analysis_status='冻结后补充',outcome=group,query_chr=target[0],query_pos=target[1],mapping=state,
                   status=status,outcome_rows_at_position=len(options),outcome_published_pair_present=bool(pair_matches),
                   exact_rsid_at_position=bool(id_matches),snp_outcome='',rsid_check='',outcome_alleles='',aligned_beta_y='',se_y='',aligned_eaf_y='',n_y='',
                   p_y='',estimated_beta_x='',method='',OR='',OR_low='',OR_high='',wald_beta='',wald_se='',wald_p='',wald_neg_log10_p='')
        if r['role']=='Fenland_original':
            extra['snp_outcome']='|'.join(sorted({o['rsid'] for o in pair_matches or id_matches}))
            extra['outcome_alleles']='|'.join(sorted({f"{o['ea']}/{o['oa']}" for o in pair_matches or id_matches}))
        if hits:
            raw,sign,strand,by,sy,af=hits[0]
            bx=float(r['bx']) if r['bx'] else None
            method='single_SNP_Wald'
            if r['role']=='proxy_candidate' and originals[r['gene']]!='retained':
                bx,method=proxy_projection(r,leads[r['gene']])
            extra.update(snp_outcome=raw['rsid'],rsid_check=('same_rsid' if match_rsid(raw) else 'coordinate_and_alleles'),
                         outcome_alleles=f"{raw['ea']}/{raw['oa']} {strand}",aligned_beta_y=sign*by,se_y=sy,
                         aligned_eaf_y=af if sign==1 or af is None else 1-af,n_y=raw['n'],p_y=raw['p'])
            if bx:
                beta=sign*by/bx; se=sy/abs(bx); logp=math.log(2)+float(log_ndtr(-abs(beta/se)))
                extra.update(estimated_beta_x=bx,method=method,
                             OR=math.exp(beta),OR_low=math.exp(beta-1.959963984540054*se),OR_high=math.exp(beta+1.959963984540054*se),
                             wald_beta=beta,wald_se=se,wald_p=math.exp(logp) or '',wald_neg_log10_p=-logp/math.log(10))
        matched_rows.append(dict(r,**extra))
    return matched_rows


def proxy_projection(r,lead):
    sys.path.insert(0,str(Path('work/postfreeze_estimates').resolve()))
    from proxy_estimates import direct_marginal, eur_genotype, prepare
    proxy=dict(gene=r['gene'],platform=r['platform'],assay=r['assay'],pos_grch38=r['pos38'],ref=r['oa'],alt=r['ea'],
               n_EUR='503',r_lead_effect_to_proxy_ALT=r['signed_r'])
    direct=direct_marginal(proxy)
    if direct:
        return direct[0],'same_assay_marginal_proxy_Wald'
    _,ann,_=prepare()
    stat=eur_genotype(r['gene'],lead,ann[r['gene']],proxy)
    return float(lead['exposure_beta'])*stat['eur_proxy_regression'],'LD_projection_Wald_approximation'


def summary(rows):
    relevant=[]; selected=[]
    for g in GENES:
        num,orig,ol,oh,h4=PUB[g]
        for outcome in ('HERMES2 HF','FinnGen R12 HF'):
            block=[r for r in rows if r['gene']==g and r['outcome']==outcome]
            lead,= [r for r in block if r['role']=='frozen_lead']
            rs={k: [r for r in block if r['role']==k] for k in ('same_assay_cis','other_platform_cis','Fenland_original','proxy_candidate')}
            usable=lambda r:r['status']=='retained'
            best=lambda seq: sorted([r for r in seq if usable(r)],key=lambda x:(-float(x['p_x_log10']),int(x['pos38'])))
            proxy_matches=[r for r in rs['proxy_candidate'] if usable(r)]
            proxies=proxy_matches if not usable(lead) else []
            direct=best(rs['same_assay_cis']); platform=best(rs['other_platform_cis'])
            for role,c in [('frozen_lead',[lead]),('best_same_assay_alternate',direct[:1]),
                           ('best_other_platform_alternate',platform[:1]),('selected_proxy',proxies[:1])]:
                if c: selected.append(dict(c[0],report_role=role))
            relevant.append(dict(analysis_status='冻结后补充',gene=g,outcome=outcome,published_n_iv=num,published_OR=orig,
                                 published_OR_low=ol,published_OR_high=oh,published_PP_H4=h4,lead=lead['rsid'],lead_status=lead['status'],
                                 lead_OR=lead['OR'],lead_OR_low=lead['OR_low'],lead_OR_high=lead['OR_high'],lead_p=lead['wald_p'],
                                 same_assay_retained=len(direct),same_assay_submitted=len(rs['same_assay_cis']),
                                 same_assay_eur_retained=sum(r['ref_EUR']=='True' for r in direct),
                                 other_platform_retained=len(platform),other_platform_submitted=len(rs['other_platform_cis']),
                                 fenland_pair_confirmed=sum(r['outcome_published_pair_present'] for r in rs['Fenland_original']),
                                 fenland_rsid_only=sum(r['status']=='published_rsid_present_original_alleles_unverified' for r in rs['Fenland_original']),
                                 fenland_submitted=len(rs['Fenland_original']),
                                 proxy_eligible=len(rs['proxy_candidate']),proxy_matched=len(proxy_matches),
                                 proxy_selected=proxies[0]['rsid'] if proxies else '',
                                 proxy_OR=proxies[0]['OR'] if proxies else '',
                                 verdict='冻结领头可估计' if usable(lead) else '冻结领头缺失，其他已归档工具可估计' if direct or platform else '未找到可协调直接工具'))
    write(OUT/'hf_positive_reference_coverage.csv',relevant)
    write(OUT/'hf_positive_reference_effects.csv',selected)
    write(OUT/'published_fenland_variant_coverage.csv',[r for r in rows if r['role']=='Fenland_original'])


def main():
    inputs=read(ROOT/'coverage_requests.csv')
    mapping={(r['chr38'],r['pos38']):r for r in read(ROOT/'coverage_mapping.csv')}
    leads={r['gene']:r for r in read('outputs/c1_stage1_leads.csv') if r['gene'] in GENES}
    finn=finn_sites(inputs)
    rows=inspect(inputs,mapping,'HERMES2 HF',outcome_records([ROOT/'hermes_target_sites.tsv',Path('work/c2/apoh_hermes.tsv')],True),leads)
    rows+=inspect(inputs,mapping,'FinnGen R12 HF',outcome_records([finn,Path('work/c2/apoh_finngen.tsv')],False),leads)
    write(OUT/'hf_instrument_coverage_all.csv',rows)
    summary(rows)
    for g in GENES:
        print(g,Counter((r['outcome'],r['role'],r['status']) for r in rows if r['gene']==g and r['role'] in ('frozen_lead','proxy_candidate')))


if __name__=='__main__':main()
