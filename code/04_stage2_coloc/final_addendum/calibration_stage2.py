import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import numpy as np

ROOT=Path('work/final_addendum')
OUT=Path('outputs/final_addendum')
ARCHIVES=Path('work/p3/raw')
BOUNDS={'DLL1':('6',170282206,170306565),'ENPEP':('4',110365733,110565285)}
CHR_LENGTH={'4':190214555,'6':170805979}
sys.path[:0]=[str(Path('work',p).resolve()) for p in ('p3','c2','c1')]+[str(Path('work').resolve())]
import extract_cis
import fetch_ld
import prepare_cis_mr as common
from harmonize import evaluate
from recompute import first_n, input_ld, ranked, snp_id


def archive_inputs(info):
    name=info['name']
    full=[ARCHIVES/name,Path('private_inputs/downloads')/name]
    partial=[Path('private_inputs/downloads')/(name+'.download')/name]
    return [(p,complete) for paths,complete in ((full,True),(partial,False)) for p in paths if p.is_file()]


def locate_member(gene, info, assay):
    chrom=BOUNDS[gene][0]
    regex=rf'[^/]+/discovery_chr{chrom}_{re.escape(assay)}:[^/]+\.gz'
    for source,complete in archive_inputs(info):
        try:
            with tarfile.open(source,'r:') as tf:
                for m in tf:
                    if m.isfile() and re.fullmatch(regex,m.name):
                        if m.offset_data+m.size<=source.stat().st_size:
                            return source,complete,m
                        break
        except (tarfile.TarError, FileNotFoundError):
            if complete and source.is_file():
                raise
    return None


def verified_input(gene, info, lead):
    assay=lead['assay']; chrom,lo,hi=BOUNDS[gene]
    received=locate_member(gene,info,assay)
    if received is None:
        raise FileNotFoundError(info['name']+' chromosome member pending')
    src,complete,member=received
    chk=info.get('published_archive',{})
    size=src.stat().st_size
    actual_md5=''
    if complete:
        if chk.get('size'):
            assert size==int(chk['size'])
        with src.open('rb') as f:
            actual_md5=hashlib.file_digest(f,'md5').hexdigest()
        if chk.get('md5'):
            assert actual_md5==chk['md5']
    receipt=ROOT/'synapse_members'/f'{gene}_chr{chrom}.gz'
    receipt.parent.mkdir(exist_ok=True)
    with tarfile.open(src,'r:') as tf:
        if complete:
            regex=rf'[^/]+/discovery_chr([\w]+)_{re.escape(assay)}:[^/]+\.gz'
            seen={m[1] for n in tf.getnames() if (m:=re.fullmatch(regex,n))}
            assert set(str(i) for i in range(1,23))<=seen, 'Incomplete European discovery archive'
        with tf.extractfile(member) as compressed,receipt.open('wb') as kept:
            shutil.copyfileobj(compressed,kept)
    assert receipt.stat().st_size==member.size
    with gzip.open(receipt,'rb') as f:
        while f.read(1<<20):
            pass
    with receipt.open('rb') as f:
        receipt_hash=hashlib.file_digest(f,'sha256').hexdigest()
    extract_cis.GENES={gene:dict(chr_hg38=chrom,gene_start_hg38=lo,gene_end_hg38=hi,chr_length_hg38=CHR_LENGTH[chrom])}
    extract_cis.WORK=ROOT
    (ROOT/'cis').mkdir(exist_ok=True)
    with gzip.open(receipt,'rt') as f:
        metadata,candidates=extract_cis.inspect_region(f,gene,'UKB_PPP',assay,extra_regional_bp=500000)
    same=[r for r in candidates if r['pos']==int(lead['pos_hg38']) and
          r['effect_allele']==lead['ea'] and r['other_allele']==lead['oa']]
    assert len(same)==1, 'Published stage 1 lead missing from archive'
    assert math.isclose(same[0]['beta'],float(lead['exposure_beta']),rel_tol=5e-5)
    assert math.isclose(same[0]['se'],float(lead['exposure_se']),rel_tol=5e-5)
    metadata.update(synapse_id=info['id'],archive=str(src),archive_available_bytes=size,full_archive_at_read=complete,
                    archive_md5=actual_md5,published_md5=chk.get('md5',''),archive_member=member.name,
                    member_offsets=[member.offset_data,member.offset_data+member.size],chromosome_gzip=str(receipt),
                    chromosome_gzip_sha256=receipt_hash,
                    confirmation='官方文件身份、染色体 gzip CRC 和 ST9 冻结 lead 已核对')
    (OUT/f'{gene.lower()}_archive_provenance.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n')
    return candidates


def prep(gene, info, stage1):
    candidates=verified_input(gene,info,stage1)
    chrom,lo,hi=BOUNDS[gene]; assay=stage1['assay']; stem=gene.lower()
    extra=[x for x in (Path('work/c2/ld')).iterdir() if x.is_dir()]
    fetch_ld.ld=ROOT/'ld'; fetch_ld.ld.mkdir(exist_ok=True)
    ref=input_ld(candidates,[*extra,fetch_ld.ld])
    needed={r['pos'] for r in candidates}-{k[1] for k in ref}
    if needed:
        fetch_ld.fetch_chrom((chrom,needed))
    ref=input_ld(candidates,[*extra,fetch_ld.ld])
    priority=[]; seen=set()
    for r in ranked(candidates,ref):
        if r['pos'] not in seen:
            priority.append(r);seen.add(r['pos'])
    flagged=len({r['pos'] for r in candidates})-len(priority)
    print(gene,len(candidates),'exposure candidates;',len(priority),'reference positions;',flagged,'without retained LD reference',flush=True)
    common.ROOT=ROOT; common.P3=ROOT
    sites=common.regional(gene,'hermes')
    exp=common.full_exposure('UKB_PPP',assay.replace(':','_'))
    center=(int(priority[0]['pos']) if priority else
            max((k for k in exp if lo-10**6<=k[0]<=hi+10**6),key=lambda k:abs(exp[k][0]/exp[k][1]))[0])
    pairs=common.regional_pairs(chrom,'UKB_PPP',assay,center,exp,{'hermes':sites})
    if not pairs:
        raise RuntimeError(f'{gene} has zero uniquely matched HERMES2 regional SNVs')
    common.write(ROOT/f'{stem}_coloc_input.csv',pairs)
    instruments=[]
    for model,threshold in (('broad',.1),('strict',.001)):
        selected=first_n(priority,threshold,ref)
        if not selected:
            instruments.append(dict(platform='UKB_PPP',assay=assay,model=model,outcome='hermes',index=0,snp='',pos='',ea='',oa='',bx='',sx='',by='',sy='',status='no_instrument_after_selection',maf=''))
            continue
        np.savetxt(ROOT/f'{gene}_UKB_PPP_{model}_R.csv',common.matrix(selected,ref,threshold),delimiter=',',fmt='%.16g')
        for index,r in enumerate(selected,1):
            ea,oa=r['effect_allele'],r['other_allele']; status,rows=evaluate(r,sites[r['pos']],ea,oa,float(r['eaf']))
            by,sy=(rows[0][1]*rows[0][3],rows[0][4]) if rows else ('','')
            instruments.append(dict(platform='UKB_PPP',assay=assay,model=model,outcome='hermes',index=index,
                                  snp=snp_id(r,ref),pos=r['pos'],ea=ea,oa=oa,bx=r['beta'],sx=r['se'],by=by,sy=sy,status=status,maf=r['maf']))
    common.write(ROOT/f'{stem}_instruments.csv',instruments)
    subprocess.run(['Rscript','--vanilla','work/c2/stage2_mr.R',gene],check=True,
                   env=dict(os.environ,STAGE2_WORK=str(ROOT),STAGE2_OUTPUT=str(OUT)))


def report():
    metadata=json.loads((ROOT/'synapse_access.json').read_text())
    stage1={r['gene']:r for r in common.read(Path('outputs/final_postfreeze/b4_hf_pipeline_calibration.csv'))}
    rows=[]
    for gene in BOUNDS:
        r=stage1[gene]; key=gene.lower(); info=metadata[gene]
        path=OUT/f'c2_{key}_coloc.csv'; iv_path=OUT/f'c2_{key}_ivw.csv'
        coloc=common.read(path)[0] if path.is_file() else {}
        iv={x['model']:x for x in common.read(iv_path)} if iv_path.is_file() else {}
        h4=coloc.get('pp_h4',''); iv_b=iv.get('broad',{}); iv_s=iv.get('strict',{})
        stage1_ok=r['matches_direction']==r['nominal_p_lt_0_05']=='True'
        assert stage1_ok
        recovered=('找回' if float(h4)>.8 else '未找回') if h4 else '无法判定'
        archive_ok=(OUT/f'{key}_archive_provenance.json').exists()
        msg=('同 assay 完整 cis 待登录获取，匿名访问 HTTP 403' if not archive_ok else
             '共定位数据不足' if not h4 else '按原阶段 1 方向、名义 P 和 PP.H4 定义')
        rows.append(dict(analysis_status='冻结后补充',gene=gene,assay=r['assay'],archive=info['name'],synapse_id=info['id'],
                         stage1_or=r['OR'],stage1_p=r['p'],stage1_direction_concordant=stage1_ok,
                         broad_k=iv_b.get('k',''),broad_or=math.exp(float(iv_b['beta'])) if iv_b.get('beta') else '',
                         strict_k=iv_s.get('k',''),strict_or=math.exp(float(iv_s['beta'])) if iv_s.get('beta') else '',
                         pp_h0=coloc.get('pp_h0',''),pp_h1=coloc.get('pp_h1',''),pp_h2=coloc.get('pp_h2',''),
                         pp_h3=coloc.get('pp_h3',''),pp_h4=h4,matched_snps=coloc.get('n_snps',''),calibration=recovered,notes=msg))
    tmp=OUT/f'.dll1_enpep_stage2_calibration.{os.getpid()}.csv'
    common.write(tmp,rows)
    tmp.replace(OUT/'dll1_enpep_stage2_calibration.csv')


if __name__=='__main__':
    if len(sys.argv)==2:
        gene=sys.argv[1]
        metadata=json.loads((ROOT/'synapse_access.json').read_text())
        stage1={r['gene']:r for r in common.read(Path('outputs/final_postfreeze/b4_hf_pipeline_calibration.csv'))}
        prep(gene,metadata[gene],stage1[gene])
    report()
