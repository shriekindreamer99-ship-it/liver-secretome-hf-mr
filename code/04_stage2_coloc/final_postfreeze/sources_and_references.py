import csv
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from frozen_analysis import DEST, read, write

sys.path.insert(0,str(Path('work/c1').resolve()))
from harmonize import COMPLEMENT, evaluate

WORK=Path('work/final_postfreeze')
PAN=Path('work/c2/final_lipid')
ST3=Path('private_inputs/exposure_sources/sun2_ST3.tsv')


def file_rows(file,delimiter=',',skip=0):
    with file.open(newline='') as f:
        for _ in range(skip):
            next(f)
        return list(csv.DictReader(f,delimiter=delimiter))


def provenance():
    source_rows=[
        ('HPA', 'HPA v26.0', '候选蛋白锁定', '人组织图谱', '—', '141 个 HPA 客观名单含 7 个锚定','https://www.proteinatlas.org/about/download'),
        ('deCODE','Ferkingstad 2021 ST01/ST02 及原 assay 边际 cis','蛋白暴露','冰岛 deCODE','GRCh38','SomaScan v4；项目以逐 assay N 为准','https://doi.org/10.1038/s41588-021-00978-w'),
        ('UKB-PPP','Sun 2023 欧裔 discovery ST3/ST9 及原 assay 边际 cis','蛋白暴露','UK Biobank','GRCh38 坐标','Olink；逐 assay N','https://doi.org/10.1038/s41586-023-06592-6'),
        ('GTEx liver','GTEx v8 Liver','肝脏转录层、补充池、来源核对','GTEx 供体','GRCh38','Liver eQTL N=208','https://doi.org/10.1126/science.aaz1776'),
        ('GTEx heart','GTEx v8 Heart Left Ventricle','阶段 F1 同位点方向','GTEx 供体','GRCh38','供体与 GTEx Liver 可能部分重叠','https://doi.org/10.1126/science.aaz1776'),
        ('Broadaway liver','Broadaway 2024 Zenodo v2 边际包','冻结后 T2','四个欧洲祖裔肝组织 microarray 队列','GRCh37','最多 N=1,183；T2 只提 APOH 和 MST1','https://zenodo.org/records/20433104'),
        ('1KG EUR','1000 Genomes NYGC 30× EUR 503','LD 参考','欧洲 5 个祖源组','GRCh38','同一参考用于原 LD 和冻结后代理核查','https://doi.org/10.1016/j.cell.2022.08.004'),
        ('Haas','GCST90029073','阶段 B 肝脂肪暴露','UKB 影像','GRCh37 坐标转换','MRI 肝脂肪 N=32,974','https://www.ebi.ac.uk/gwas/studies/GCST90029073'),
        ('FinnGen NAFLD','FinnGen R13 NAFLD','阶段 B 备份暴露','芬兰 FinnGen','GRCh38','3,943 病例、496,243 对照','https://r13.risteys.finngen.fi/endpoints/NAFLD'),
        ('LV mass','Nicholls GCST90797578','主要结局','UKB 影像欧裔','GRCh38','研究登记 N=56,204；逐 SNP N 可不同','https://www.ebi.ac.uk/gwas/studies/GCST90797578'),
        ('HERMES2 HF','Pheno1 EUR FORMAT-METAL','主要结局、B4 流程校准','含 UKB、deCODE、FinnGen R3、MVP 等','GRCh37','队列表 139,533 病例、1,568,809 对照；逐 SNP N 可不同','https://doi.org/10.1038/s41588-024-02064-3'),
        ('FinnGen HF','FinnGen R12 I9_HEARTFAIL','HF 敏感性、替代覆盖','芬兰 FinnGen','GRCh38','37,653 病例、462,695 对照','https://r12.risteys.finngen.fi/endpoints/I9_HEARTFAIL'),
        ('LVEF','GCST90435261','次要结局登记及官方归档','UKB 影像','GRCh37','N=36,083','https://www.ebi.ac.uk/gwas/studies/GCST90435261'),
        ('GLS','GCST90435266','次要结局登记及官方归档','UKB 影像','GRCh37','N=35,052','https://www.ebi.ac.uk/gwas/studies/GCST90435266'),
        ('FinnGen HHD','FinnGen R12 I9_HYPTENSHD','次要结局登记','芬兰 FinnGen','GRCh38','11,728 病例、345,634 对照','https://r12.risteys.finngen.fi/endpoints/I9_HYPTENSHD'),
        ('Pan-UKB lipids','Pan-UKB EUR IRNT 30640/30780/30870','APOH 血脂区域；B5 血脂可得性','UKB','GRCh37','ApoB、LDL-C、TG；本项目已有 APOH 区域','https://pan.ukbb.broadinstitute.org/downloads/'),
        ('Bell iron','Bell 2021 serum iron','B5 血清铁来源核对','deCODE、INTERVAL、DBDS','发布 GRCh38','N=163,511；未归档本配对原位点','https://doi.org/10.1038/s42003-020-01575-z'),
        ('Pereira HF','Pereira 2023 Fenland pQTL 与 HERMES/MVP HF','B4 发表方向与共定位支持','Fenland；HERMES、MVP','—','基准结果取表 2','https://doi.org/10.1038/s41467-023-39253-3'),
        ('Organ imaging','Nature Communications 2026 17:8565','B6 面板覆盖','UKB-PPP／UKB 多器官影像','—','2,923 种蛋白；只用既有面板映射','https://doi.org/10.1038/s41467-026-74715-4'),
    ]
    fields='dataset version role cohort build scope source'.split()
    write('a3_data_sources.csv',[dict(zip(fields,r)) for r in source_rows])
    cols=('LV mass','HERMES2 HF','FinnGen HF','LVEF','GLS','FinnGen HHD','Haas','Pan-UKB lipids','Bell iron')
    p_ukb=('可能部分','共同 UKB，个体交集人数未发布')
    p_ice=('可能部分','共同冰岛 deCODE，个体交集人数未发布')
    p_finn=('可能部分','共同 FinnGen，发布代次或表型不同，个体交集未知')
    seperate=('无共同队列','已知来源队列不同')
    no_known=('无已知重叠','发布队列名录未列出共同队列，个体交集未核实')
    missing=('未核实','当前未能核实此组合的个体交集或共同队列')
    same=('同一数据源','本表引用同一发布的同一表型')
    matrix={
        'deCODE':(seperate,p_ice,seperate,seperate,seperate,seperate,seperate,seperate,p_ice),
        'UKB-PPP':(p_ukb,p_ukb,seperate,p_ukb,p_ukb,seperate,p_ukb,p_ukb,no_known),
        'GTEx liver':(seperate,no_known,seperate,seperate,seperate,seperate,seperate,seperate,no_known),
        'Broadaway liver':(no_known,no_known,no_known,no_known,no_known,no_known,no_known,no_known,no_known),
        'Haas':(p_ukb,p_ukb,seperate,p_ukb,p_ukb,seperate,same,p_ukb,no_known),
        'FinnGen NAFLD':(seperate,p_finn,p_finn,seperate,seperate,p_finn,seperate,seperate,no_known),
        'HERMES2 HF':(p_ukb,same,p_finn,p_ukb,p_ukb,p_finn,p_ukb,p_ukb,p_ice),
        'Pereira HERMES/MVP HF':(p_ukb,('可能部分','旧 HERMES/MVP 与 HERMES2 共享来源，实际个体交集未知'),
                              missing,p_ukb,p_ukb,missing,p_ukb,p_ukb,missing),
    }
    wide=[]; long=[]
    for exposure,status in matrix.items():
        wide.append(dict(exposure=exposure,**{c:s[0] for c,s in zip(cols,status)}))
        long.extend(dict(dataset_1=exposure,dataset_2=c,overlap=l,basis=v) for c,(l,v) in zip(cols,status))
    long.extend([
        dict(dataset_1='GTEx liver',dataset_2='GTEx heart',overlap='可能部分',basis='同一 GTEx v8 供体库，各组织筛选不同，未数实际交集'),
        dict(dataset_1='deCODE',dataset_2='Broadaway liver',overlap='无已知重叠',basis='已有文献列不同来源队列'),
        dict(dataset_1='UKB-PPP',dataset_2='Broadaway liver',overlap='无已知重叠',basis='已有文献列不同来源队列'),
        dict(dataset_1='UKB-PPP',dataset_2='Organ imaging',overlap='可能部分',basis='跨器官研究使用同一 UKB-PPP 测量平台及 UKB 影像，研究分组和个体交集未核实'),
        dict(dataset_1='LV mass',dataset_2='Organ imaging',overlap='可能部分',basis='两者使用 UKB 心脏 MRI，纳入和 QC 规则不同')])
    write('a3_overlap_matrix.csv',wide)
    write('a3_overlap_pair_details.csv',long)


def beta_ci(by,sy,bx):
    estimate=by/bx; se=sy/abs(bx)
    z=1.959963984540054
    return estimate,se,estimate-z*se,estimate+z*se,math.erfc(abs(estimate/se)/math.sqrt(2))


def calibration():
    definitions={'TNFSF12':(.96,.79),'DLL1':(.87,.75),'ENPEP':(.96,.74),'TNXB':(1.03,.61),'SIRPA':(.98,.56)}
    exposures={r['gene']:r for r in file_rows(WORK/'b4_exposure_prescreen.csv')}
    loci={r['gene']:r for r in file_rows(WORK/'b4_hermes_query.csv')}
    assert set(definitions)==set(exposures)==set(loci)
    raw=defaultdict(list)
    for x in file_rows(WORK/'b4_hermes_snp_rows.tsv','\t'):
        raw[x['chr'].removeprefix('chr'),x['pos_b37']].append(dict(ea=x['A1'],oa=x['A2'],beta=x['A1_beta'],se=x['se'],eaf=x['A1_freq'],rsid=x['rsID'],n=x['N_total'],cases=x['N_case']))
    results=[]
    for g,(or0,h4) in definitions.items():
        r=exposures[g]; l=loci[g]; ea,oa=r['ea'],r['oa']
        if l['strand']=='-':
            ea,oa=ea.translate(COMPLEMENT),oa.translate(COMPLEMENT)
        status, extracted=evaluate(r, raw[l['chr_b37'],l['pos_b37']],ea,oa,float(r['eaf']))
        row=dict(r,published_or=or0,published_PP_H4=h4,expected_direction='increase' if or0>1 else 'decrease',
                 outcome='HERMES2 Pheno1 EUR',query_b37=l['chr_b37']+':'+l['pos_b37'],outcome_rsid='',outcome_N=None,outcome_cases=None,
                 outcome_aligned_eaf=None,stage1_harmonization=status,beta=None,se=None,ci_low=None,ci_high=None,OR=None,OR_low=None,OR_high=None,
                 p=None,matches_direction=None,nominal_p_lt_0_05=None,coloc_PP_H4=None,
                 coloc_status='同 assay 完整区域未归档',calibration='无法完整评估',
                 overlap='可能部分，UKB-PPP 与 HERMES2 共用 UKB，交集人数未知',
                 locus_note='MHC 区域，复杂 LD' if g=='TNXB' else '')
        if extracted:
            x,sign,strand,by,sy,af=extracted[0]
            b,se,lo,hi,p=beta_ci(by*sign,sy,float(r['exposure_beta']))
            same=(b>0)==(or0>1) and b!=0
            row.update(outcome_rsid=x['rsid'],outcome_N=x['n'],outcome_cases=x['cases'],
                       outcome_aligned_eaf=(af if sign==1 else 1-af) if af is not None else None,
                       beta=b,se=se,ci_low=lo,ci_high=hi,OR=math.exp(b),OR_low=math.exp(lo),OR_high=math.exp(hi),p=p,
                       matches_direction=same,nominal_p_lt_0_05=p<.05,
                       calibration='阶段 1 过关，共定位缺数据' if same and p<.05 else '阶段 1 方向不符' if not same else '阶段 1 未达名义显著')
        else:
            row['calibration']='阶段 1 位点不可估计'
        results.append(row)
    write('b4_hf_pipeline_calibration.csv',results)
    return results


def biology():
    refs=[('APOC3','TG','30870','increase','https://doi.org/10.1056/NEJMoa1307095'),
          ('PCSK9','LDL-C','30780','increase','https://doi.org/10.1056/NEJMoa054013'),
          ('ANGPTL3','TG','30870','increase','https://pmc.ncbi.nlm.nih.gov/articles/PMC11182694/'),
          ('ANGPTL3','LDL-C','30780','increase','https://pmc.ncbi.nlm.nih.gov/articles/PMC11182694/'),
          ('HAMP','serum iron','','decrease','https://doi.org/10.1038/s42003-020-01575-z')]
    leads={r['gene']:r for r in read('c1_stage1_leads.csv')}
    f={r['field']:r for r in json.loads((PAN/'lipid_source.json').read_text())['study']}
    results=[]
    for gene,outcome,field,direction,citation in refs:
        r=leads[gene]
        platform,snp,chrom,position=(r[k] for k in ('platform','lead_snp','chr_hg38','pos_hg38'))
        assert platform=='deCODE' and float(r['exposure_first_stage_f'])>10
        if field:
            assert chrom!='17'
            region='chr17:'+ '–'.join(map(str,f[field]['covered_grch37']))+' (GRCh37)'
            detail=f'本地 Pan-UKB 仅有 {region}，冻结工具在 chr{chrom}'
            source=f'Pan-UKB EUR IRNT {field}'
            source_url=f[field]['url']
            overlap='无共同队列，冰岛 deCODE 与英国 UKB'
        else:
            detail='公开 GWAS 已核实，本地无可追溯的 rs185716928 血清铁边际行'
            source='Bell et al. 2021 serum iron, N=163511'
            source_url=citation
            overlap='可能部分，共同冰岛 deCODE；英国 INTERVAL 与丹麦 DBDS 亦纳入铁 GWAS，交集人数未知'
        results.append(dict(gene=gene,outcome=outcome,in_main_pool=True,qualified_frozen_instrument=True,assay=r['assay'],lead=snp,
                            chr_hg38=chrom,pos_hg38=position,F=r['exposure_first_stage_f'],expected_direction=direction,
                            expected_evidence=citation,outcome_version=source,version_url=source_url,sample_overlap=overlap,
                            status='不可估计',reason=detail,beta=None,se=None,ci_low=None,ci_high=None,p=None))
    write('b5_biological_reference_5.csv',results)
    return results


def tokens(value):
    return set(re.findall(r'[A-Z0-9]+',str(value).upper()))


def imaging():
    assays=file_rows(ST3,'\t',skip=1)
    aliases=defaultdict(set)
    for r in file_rows(Path('work/assays.csv')):
        if r['platform']=='UKB_PPP': aliases[r['gene']].add(r['assay'])
    locked={r['gene']:r for r in read('list_locked.csv')}
    results=[]
    for lead in read('c1_stage1_leads.csv'):
        g=lead['gene']; ids=tokens(locked[g]['uniprot'])
        direct=[]; composite=[]
        for row in assays:
            assay=row['UKBPPP ProteinID']; symbols=tokens(row['Gene symbol']); targets=tokens(row['Assay Target'])
            accessions=tokens(row['UniProt']); id_match=bool(ids&accessions) or (g=='MST1' and 'P26927' in accessions)
            direct_match=(g in symbols or g in targets) and bool(id_match or assay in aliases[g])
            if direct_match and len(accessions)==1 and len(symbols)==1 and len(targets)==1:
                direct.append(assay)
            elif direct_match or assay in aliases[g]:
                composite.append(assay)
        direct=sorted(set(direct)); composite=sorted(set(composite))
        results.append(dict(gene=g,ensembl=lead['ensembl_id'],uniprot=locked[g]['uniprot'],main_assay=lead['assay'],
                            coverage='单靶 assay 可映射' if direct else '仅复合/多靶 assay 可映射' if composite else '未在所用 Olink 面板映射',
                            single_target_assays=';'.join(direct),compound_assays=';'.join(composite),
                            idp_specific_availability='未核实',study_doi='10.1038/s41467-026-74715-4'))
    assert len(results)==117
    write('b6_cross_organ_coverage_117.csv',results)
    return results


if __name__=='__main__':
    provenance()
    cal=calibration()
    bio=biology()
    img=imaging()
    for r in cal:
        print(r['gene'],r['OR'],r['p'],r['calibration'])
    print(Counter(r['coverage'] for r in img))
