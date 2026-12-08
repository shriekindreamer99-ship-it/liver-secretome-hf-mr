import csv
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests

work = Path("work")
target = work/"vep_results.json"
old = json.loads(target.read_text()) if target.exists() else {}
url = "https://rest.ensembl.org/vep/human/region"
with Path("outputs/iv_availability.csv").open() as f:
    queries = sorted({f'{r["lead_chr"]} {r["lead_pos_hg38"]} . {r["lead_ref_hg38"]} {r["lead_alt_hg38"]} . . .'
                      for r in csv.DictReader(f) if r["lead_snp"]})
unsubmitted = [q for q in queries if q not in old]
def annotate(items):
    for attempt in range(3):
        try:
            resp = requests.post(url,headers={"Accept":"application/json"},json={"variants":items},timeout=(10,55))
            resp.raise_for_status()
            result = {x["input"]:x for x in resp.json() if x["assembly_name"]=="GRCh38"}
            if set(items)-set(result):
                print("Absent VEP responses",set(items)-set(result),flush=True)
            return result
        except (requests.RequestException,ValueError) as e:
            if len(items)>1 and getattr(e,"response",None) is not None and e.response.status_code==400:
                mid=len(items)//2
                return {**annotate(items[:mid]),**annotate(items[mid:])}
            if attempt==2:
                print("VEP failure:",len(items),str(e),flush=True)
                return {}
            time.sleep(attempt+1)
with ThreadPoolExecutor(max_workers=4) as ex:
    for result in ex.map(annotate,[unsubmitted[i:i+30] for i in range(0,len(unsubmitted),30)]):
        old.update(result)
        tmp=work/"vep_results.json.tmp"
        tmp.write_text(json.dumps(old,separators=(",",":")))
        tmp.replace(target)
print("VEP current",sum(q in old for q in queries),"/",len(queries),"new",len(unsubmitted),flush=True)
