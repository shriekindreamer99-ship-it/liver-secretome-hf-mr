import concurrent.futures,hashlib,html,json,pathlib,re,requests,zipfile

ROOT=pathlib.Path('work/observational_precheck')
pub=html.unescape((ROOT/'shah/publisher.html').read_text())
links=sorted(set(re.findall(r'https?://[^"<>\s]+?44680_MOESM\d+_ESM\.(?:xlsx|pdf|csv|zip|docx)',pub)),key=lambda u:int(re.search(r'MOESM(\d+)',u).group(1)))

def download(task):
    u,path=task
    for address in [u,u.replace('static-content.springer.com/esm','media.springernature.com/full/springer-static/esm')]:
        try:
            resp=requests.get(address,timeout=(10,60));resp.raise_for_status(); b=resp.content
            assert b.startswith(b'%PDF' if path.suffix=='.pdf' else b'PK\x03\x04'),b[:36]
            path.write_bytes(b)
            if path.suffix=='.xlsx':
                with zipfile.ZipFile(path) as f:assert 'xl/workbook.xml' in f.namelist() and f.testzip() is None
            print(path.name,len(b),flush=True)
            return dict(file=str(path),url=u,retrieved_via=address,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        except Exception as e:
            failure=str(e)
    return dict(file=str(path),url=u,error=failure)

jobs=[(u,ROOT/'shah'/u.split('/')[-1]) for u in links]
xt=(ROOT/'metadata/hermes_full.xml').read_text()
dl=[(u,ROOT/'metadata'/u.split('/')[-1]) for u in []]
print('Henry publisher assets from XML', sorted(set(re.findall(r's41588[^"<> ]+\.(?:pdf|xlsx|txt|zip)',xt)))[:20],flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=9) as ex:
    report=list(ex.map(download,jobs))
(ROOT/'shah/download_receipts.json').write_text(json.dumps(report,indent=2)+'\n')
assert all('error' not in d for d in report),[d for d in report if 'error' in d]
