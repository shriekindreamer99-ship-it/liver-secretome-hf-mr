import csv
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

from collect_p3_inputs import OUTPUT, WORK, read_csv

synapse_root = "https://www.synapse.org/Synapse:syn51365303"
rest = "https://repo-prod.prod.sagebase.org/repo/v1/entity/child"
panels = {r["assay"]: r["panel"] for r in read_csv(WORK / "ukb_panels.csv")}


def make_row(r):
    gene, platform, assay = (r[k] for k in ("gene", "platform", "assay"))
    priority = "1_P8_先下载" if r["scope"] == "P8_pending" else "2_P3_其余主池"
    if platform == "deCODE":
        query = assay + "_"
        name = query + "*.txt.gz"
        url = r["source_release_url"]
        status = "在官方目录按 assay 文件名前缀搜索，保留原名"
    else:
        query = assay.split(":")[2]
        name = f'{assay.replace(":", "_")}_{panels[assay]}.tar'
        syn_id = ""
        try:
            res = requests.post(rest, json={"parentId": "syn51365303", "entityName": name}, timeout=(5, 9))
            if res.ok:
                syn_id = res.json()["id"]
                assert re.fullmatch(r"syn\d+", syn_id)
        except (requests.RequestException, ValueError, KeyError):
            pass
        url = f"https://www.synapse.org/Synapse:{syn_id}" if syn_id else synapse_root
        status = "已匹配 Synapse 文件" if syn_id else "在欧洲 discovery 目录按 OID 搜索"
    return dict(priority=priority, gene=gene, platform="UKB-PPP" if platform == "UKB_PPP" else platform,
                assay=assay, search=query, archive_name_or_pattern=name, official_url=url, note=status)


need = [r for r in read_csv(OUTPUT / "p3_assay_manifest.csv") if r["full_cis_status"].startswith("requires_")]
need.sort(key=lambda r: (r["scope"] != "P8_pending", r["platform"] != "deCODE", r["gene"], r["assay"]))
with ThreadPoolExecutor(max_workers=8) as e:
    rows = list(e.map(make_row, need))
assert Counter(r["platform"] for r in rows) == {"deCODE": 130, "UKB-PPP": 89}
assert Counter(r["platform"] for r in rows if r["priority"].startswith("1_")) == {"deCODE": 11, "UKB-PPP": 4}
path = OUTPUT / "P3_人工下载清单.csv"
with path.open("w", encoding="utf-8-sig", newline="") as f:
    writer = csv.DictWriter(f, list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
for r in rows[:15]:
    print(r["gene"], r["archive_name_or_pattern"], r["official_url"], sep="\t")
print("UKB-PPP linked", sum(r["note"] == "已匹配 Synapse 文件" for r in rows), "/ 89")
