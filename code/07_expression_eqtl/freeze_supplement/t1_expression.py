"""Apply the archived expression description rules to 16 entered genes."""
import csv
import io
import json
import re
import zipfile
from collections import Counter
from pathlib import Path

OUT=Path('outputs')
ROOT=Path('work/freeze_supplement/expression_raw')


def read_tsv(name):
    with zipfile.ZipFile(ROOT/name) as z:
        [member]=z.namelist()
        with z.open(member) as raw:
            yield from csv.DictReader(io.TextIOWrapper(raw,encoding='utf-8'),delimiter='\t')


def write(name,rows):
    with (OUT/name).open('w',newline='') as stream:
        writer=csv.DictWriter(stream,list(rows[0])); writer.writeheader(); writer.writerows(rows)


if __name__=='__main__':
    gtex=json.loads((ROOT/'gtex_v8.json').read_text())
    ids={r['gencodeId'].split('.')[0]:g for g,r in gtex.items()}
    bulk={(r['Gene'],r['Tissue']):float(r['nTPM']) for r in read_tsv('rna_tissue_consensus.tsv.zip')
          if r['Gene'] in ids and r['Tissue'] in ('liver','heart muscle')}
    assert len(bulk)==32
    authors={r['Tissue']:r for r in read_tsv('rna_single_cell_datasets.tsv.zip')}
    assert authors['liver']['Data source']=='GSE115469' and authors['heart muscle']['Data source']=='GSE183852'
    tissue_cells=json.loads((ROOT/'hpa_v26_tissue_cells.json').read_text())
    assert len(tissue_cells)==32
    cells={}
    long=[]
    for x in tissue_cells:
        tissue=x['tissue'].replace('+',' ')
        sid=x['ensembl_id']
        gene=x['gene']
        assert ids[sid]==gene
        type_values={}
        for cell in x['data']:
            label=cell['label']
            value=float(cell['value'])
            m=re.search(r'<br>([\d,]+) cells<br>([\d.]+) nCPM',cell['tooltip'])
            assert m and float(m[2])==value and label not in type_values, cell
            type_values[label]=value
            long.append(dict(gene=gene,ensembl_id=sid,tissue=tissue,cell_type=label,
                             cell_type_id=cell['cell_type_id'],atlas_cells_or_nuclei=int(m[1].replace(',','')),
                             HPA_v26_nCPM=value,GEO=authors[tissue]['Data source'], technique=authors[tissue]['Technique'],
                             HPA_panel_url=x['url']))
        cells[(gene,tissue)]=type_values
    for tissue in ('liver','heart muscle'):
        reference=set(cells[('APOH',tissue)])
        assert all(set(cells[g,tissue])==reference for g in gtex),tissue
    rows=[]
    for gene,x in gtex.items():
        sid=x['gencodeId'].split('.')[0]
        b={r['tissueSiteDetailId']:float(r['median']) for r in x['expression_api_records']}
        liver=cells[gene,'liver']; heart=cells[gene,'heart muscle']
        liver_max=max(liver,key=liver.get)
        heart_max=max(heart,key=heart.get)
        other_liver=max((c for c in liver if c!='Hepatocytes'),key=liver.get)
        hep=liver['Hepatocytes']
        hep_dominant=hep>=1 and liver_max=='Hepatocytes' and hep>=2*liver[other_liver]
        heart_evidence={'GTEx_心耳':b['Heart_Atrial_Appendage'],'GTEx_左心室':b['Heart_Left_Ventricle'],
                        'HPA_心肌组织':bulk[sid,'heart muscle'],'HPA_心脏细胞最高':heart[heart_max]}
        triggers=[name for name,value in heart_evidence.items() if value>=2]
        if triggers:
            label='不能排除局部产生'
        elif hep_dominant and max(heart_evidence.values())<1:
            label='支持循环途径'
        else:
            label='描述证据不足'
        rows.append(dict(gene=gene,ensembl_id=sid,GTEx_v8_GENCODE=x['gencodeId'],GTEx_liver_TPM=b['Liver'],
                         GTEx_heart_left_ventricle_TPM=b['Heart_Left_Ventricle'],
                         GTEx_heart_atrial_appendage_TPM=b['Heart_Atrial_Appendage'],
                         HPA_liver_nTPM=bulk[sid,'liver'],HPA_heart_muscle_nTPM=bulk[sid,'heart muscle'],
                         liver_HPA_max_cell_type=liver_max,liver_HPA_max_nCPM=liver[liver_max],
                         hepatocytes_HPA_nCPM=hep,top_other_liver_cell=other_liver,
                         top_other_liver_cell_HPA_nCPM=liver[other_liver],hepatocyte_dominant=hep_dominant,
                         liver_cell_types_n=len(liver),heart_HPA_max_cell_type=heart_max,
                         heart_HPA_max_nCPM=heart[heart_max],cardiomyocytes_HPA_nCPM=heart['Cardiomyocytes'],
                         heart_cell_types_n=len(heart),heart_expression_triggers=' | '.join(triggers),
                         missing_sources='',interpretation=label,HPA_liver_atlas='GSE115469',HPA_heart_atlas='GSE183852'))
    write('t1_tissue_expression_16.csv',rows)
    write('t1_celltype_expression_16.csv',long)
    print(Counter(r['interpretation'] for r in rows),len(long))
    for r in rows:
        print(r['gene'],r['interpretation'],r['liver_HPA_max_cell_type'],r['hepatocytes_HPA_nCPM'],
              r['heart_HPA_max_cell_type'],r['heart_HPA_max_nCPM'],r['cardiomyocytes_HPA_nCPM'],r['heart_expression_triggers'])
