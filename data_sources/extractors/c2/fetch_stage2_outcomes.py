import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path("work/c2")
ENDPOINTS = ("lv_mass","hermes","finngen")


def fetch(job):
    gene, endpoint, region = job
    stem = gene.lower()
    path = ROOT/f"{stem}_{endpoint}.tsv"
    if path.is_file():
        return (gene,endpoint,0)
    command = (["Rscript","--vanilla",str(ROOT/"get_regional_hermes.R")] if endpoint=="hermes" else
               ["python3",str(ROOT/"get_regional_outcome.py"),endpoint])
    low = max(1,int(region["gene_start_hg38"])-1500000)
    high = int(region["gene_end_hg38"])+1500000
    with (ROOT/f"{stem}_{endpoint}.fetch.log").open("w") as f:
        status = subprocess.run(command+[gene,region["chr_hg38"],str(low),str(high)],
                                stdout=f,stderr=subprocess.STDOUT).returncode
    print(gene,endpoint,status,flush=True)
    return (gene,endpoint,status)


if __name__=="__main__":
    with Path("outputs/list_locked.csv").open() as f:
        genes = {r["gene"]:r for r in csv.DictReader(f)}
    jobs = [(gene,endpoint,genes[gene]) for gene in sys.argv[1:] for endpoint in ENDPOINTS]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(fetch,jobs))
    raise SystemExit(int(any(code for _,_,code in results)))
