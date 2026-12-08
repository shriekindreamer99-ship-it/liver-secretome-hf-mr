"""Retrieve versioned HPA v26 and GTEx v8 expression for the fixed T1 panel."""
import csv
import json
import re
from itertools import product
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

ROOT=Path('work/freeze_supplement/expression_raw')
HPA='https://www.proteinatlas.org/download/tsv/'
GTEX='https://gtexportal.org/api/v2/'
TISSUES=('Liver','Heart_Left_Ventricle','Heart_Atrial_Appendage')
FILES=('rna_tissue_consensus.tsv.zip','rna_single_cell_datasets.tsv.zip')


def get(url, **kwargs):
    response=requests.get(url,timeout=(12,55),**kwargs)
    response.raise_for_status()
    return response


def hpa_file(name):
    dest=ROOT/name
    if not dest.exists():
        temp=dest.with_suffix('.part')
        with get(HPA+name,stream=True) as response, temp.open('wb') as stream:
            for block in response.iter_content(1<<20):
                stream.write(block)
            declared=response.headers.get('Content-Length')
            if declared:
                assert stream.tell()==int(declared)
        temp.rename(dest)
    print(name,dest.stat().st_size,flush=True)


def gtex_record(gene, stable_id):
    ref=get(GTEX+'reference/gene',params={'geneId':gene,'genomeBuild':'GRCh38/hg38','gencodeVersion':'v26'}).json()['data']
    ids=[r['gencodeId'] for r in ref if r['gencodeId'].split('.')[0]==stable_id]
    assert len(ids)==1, (gene,stable_id,ref)
    expr=get(GTEX+'expression/medianGeneExpression',params={'gencodeId':ids[0],'datasetId':'gtex_v8',
                      'tissueSiteDetailId':TISSUES}).json()['data']
    values={r['tissueSiteDetailId']:r['median'] for r in expr}
    assert len(expr)==3 and set(values)==set(TISSUES), (gene,ids[0],expr)
    print(gene,ids[0],values,flush=True)
    return gene, {'gencodeId':ids[0], 'expression_api_records':expr}


def gtex():
    with open('outputs/c1_stage1_leads.csv') as stream:
        ids={r['gene']:r['ensembl_id'] for r in csv.DictReader(stream)}
    with open('outputs/c1_stage2_entry.csv') as stream:
        genes=[r['gene'] for r in csv.DictReader(stream)]
    assert len(set(genes))==16
    with ThreadPoolExecutor(max_workers=6) as pool:
        out=dict(pool.map(lambda g: gtex_record(g,ids[g]), genes))
    (ROOT/'gtex_v8.json').write_text(json.dumps(out,indent=2)+'\n')


def hpa_cell_types(item):
    tissue, gene, sid = item
    url=f'https://www.proteinatlas.org/{sid}-{gene}/single+cell/{tissue}'
    pattern=re.compile(r"#sc_detail_summary'\)\.barChart\((\[.*?\]),", re.DOTALL)
    # Read only through the published cell-type chart before the per-cell plot payload.
    response_body = bytearray()
    with get(url,stream=True) as response:
        for chunk in response.iter_content(32768):
            response_body.extend(chunk)
            match = pattern.search(response_body.decode('utf-8',errors='replace'))
            if match:
                break
        else:
            raise ValueError(f'No HPA tissue cell-type chart for {gene} {tissue}')
    rows=json.JSONDecoder().raw_decode(match.group(1))[0]
    assert isinstance(rows,list) and rows and all('nCPM' in r['tooltip'] for r in rows)
    assert all(r['url']=='#'+tissue.replace('+','_') for r in rows)
    assert ('Hepatocytes' if tissue=='liver' else 'Cardiomyocytes') in {r['label'] for r in rows}
    return {'gene':gene,'ensembl_id':sid,'tissue':tissue,'url':response.url,'data':rows}


def hpa_cells():
    source = json.loads((ROOT/'gtex_v8.json').read_text())
    tasks = [(t,g,r['gencodeId'].split('.')[0]) for t,(g,r) in product(('liver','heart+muscle'),source.items())]
    with ThreadPoolExecutor(max_workers=8) as pool:
        out=list(pool.map(hpa_cell_types,tasks))
    (ROOT/'hpa_v26_tissue_cells.json').write_text(json.dumps(out,indent=2)+'\n')
    print('HPA cells',len(out),flush=True)


if __name__=='__main__':
    ROOT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        futures=[pool.submit(hpa_file,f) for f in FILES]
        if not (ROOT/'gtex_v8.json').exists():
            futures.append(pool.submit(gtex))
        for task in futures:
            task.result()
    hpa_cells()
