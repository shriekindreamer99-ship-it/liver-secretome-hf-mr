import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path("work/c2")


def run(parts):
    subprocess.run(parts,check=True)


def prepare_gene(gene):
    with (ROOT/f"{gene.lower()}_followup.log").open("w") as log:
        for command in (["python3",str(ROOT/"prepare_cis_mr.py"),gene],
                        ["Rscript","--vanilla",str(ROOT/"stage2_mr.R"),gene]):
            subprocess.run(command,check=True,stdout=log,stderr=subprocess.STDOUT)
    print(gene,"MR and cardiac colocalization complete",flush=True)


def liver_gene(gene):
    with (ROOT/f"{gene.lower()}_liver.log").open("w") as log:
        for command in (["python3",str(ROOT/"liver_coloc_input.py"),gene],
                        ["Rscript","--vanilla",str(ROOT/"liver_coloc.R"),gene]):
            subprocess.run(command,check=True,stdout=log,stderr=subprocess.STDOUT)
    print(gene,"liver colocalization complete",flush=True)


def batch(name, genes):
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [
            pool.submit(run,["python3","-u",str(ROOT/"extract_stage2.py"),name,*genes]),
            pool.submit(run,["python3","-u",str(ROOT/"fetch_stage2_outcomes.py"),*genes]),
        ]
        for job in jobs:
            job.result()
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(prepare_gene,genes))
    if genes==["HP"]:
        return
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [
            pool.submit(run,["python3","-u",str(ROOT/"fetch_liver_eqtl.py"),*genes]),
            pool.submit(run,["python3","-u",str(ROOT/"gtex_batch1.py"),*genes]),
        ]
        for job in jobs:
            job.result()
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(liver_gene,genes))


if __name__=="__main__":
    name,*genes = sys.argv[1:]
    batch(name,genes)
