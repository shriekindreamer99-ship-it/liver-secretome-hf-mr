import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

OUT, WORK, P3 = Path("outputs"), Path("work/c2"), Path("work/p3")
RAW = (P3/"raw").resolve()
DESKTOP = Path("private_inputs/prior_hf_project")
LOCATIONS = (RAW, Path("private_inputs/downloads"), DESKTOP/"data/pQTL/decode_regional",
             DESKTOP, Path("private_inputs/prior_pqtl_project"))
BATCHES = {"第一批": "SELENOP ITIH3 ITIH1 APOH AGT", "第二批": "LEAP2 NPW",
           "第三批": "LPA MST1 C2 APOA2", "锚定": "HAMP TF CP HP FGF21"}
ORDER = {gene: batch for batch, genes in BATCHES.items() for gene in genes.split()}
SYN = "https://www.synapse.org/Synapse:"
FORM = "https://download.decode.is/form/folder/proteomics"
CSV = "阶段2_全部探针与下载状态.csv"
REPORT = "阶段2_探针清单与人工表单.md"


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))


def metadata():
    frozen = {r["gene"]: r["assay"] for r in read(OUT/"c1_stage2_entry.csv")}
    assert set(ORDER) == set(frozen)
    assays = [r for r in read(Path("work/assays.csv")) if r["gene"] in ORDER]
    panels = {r["assay"]:r["panel"] for r in read(P3/"ukb_panels.csv")}
    catalog = json.loads((P3/"decode_authorized_catalog.json").read_text())["files"]
    decode = {m[1]:r for r in catalog if (m:=re.fullmatch(r"(\d+_\d+)_.+\.txt\.gz",r["Key"]))}
    checksums = json.loads((WORK/"stage2_decode_checksums/verified_metadata.json").read_text())
    ukb = {r["name"]:r for r in json.loads((WORK/"ukb_stage2_official_filelist.json").read_text())}
    names = {r["assay"]: f'{r["assay"].replace(":","_")}_{panels[r["assay"]]}.tar'
             for r in assays if r["platform"]=="UKB_PPP"}
    accessions = {r["accession"] for r in assays}
    assert {n for n in ukb if n.split("_",1)[0] in ORDER or set(n.split("_")[1:]) & accessions}==set(names.values())
    rows = []
    for gene, batch in ORDER.items():
        for item in sorted((r for r in assays if r["gene"]==gene), key=lambda r:(r["platform"]!="deCODE",r["assay"])):
            a = item["assay"]
            if item["platform"]=="deCODE":
                platform, f = "deCODE", decode[a]
                assert item["included"]=="True"
                name, size, syn, panel, url = f["Key"], int(f["Size"]), "", "", FORM
                md5, checksum_scope = checksums[a]
            else:
                platform, name = "UKB-PPP", names[a]
                f = ukb[name]
                assert f["parentId"]=="syn51365303"
                size, md5, syn = int(f["dataFileSizeBytes"]), f["dataFileMD5Hex"], f["id"]
                panel, url, checksum_scope = panels[a], SYN+syn, "原始 tar"
            assert size>0 and re.fullmatch("[0-9a-f]{32}",md5)
            use = ("按分批取完整 cis" if batch!="锚定" else "HP 排除最强 SNP" if a=="3054_3" else "仅盘点")
            rows.append(dict(gene=gene,batch=batch,platform=platform,assay=a,uniprot=item["accession"],
                             panel=panel,supplement_row=item["source_row"],archive=name,official_bytes=size,
                             official_md5=md5,md5_scope=checksum_scope,synapse_id=syn,official_url=url,
                             stage1_frozen_assay=a==frozen[gene],planned_use=use))
    assert Counter(r["platform"] for r in rows)=={"deCODE":14,"UKB-PPP":11}
    return rows


def survey(row, now):
    name, size, md5 = (row[k] for k in ("archive","official_bytes","official_md5"))
    paths = [p for root in LOCATIONS for p in (root/name,*root.glob(name.removesuffix(".tar")+" ([0-9]*).tar")) if p.is_file()]
    candidates = [d/(name+".part") for d in (P3/"decode_transfer_initial",P3/"decode_transfer_paused",P3/"decode_transfer_v2",
                                             WORK/"targeted_transfer",WORK/"targeted_full_retry")]
    candidates += [p for d in LOCATIONS for p in (d/(name+".download")/name,d/(name+".crdownload"),d/(name+".part"))]
    complete, failed = [], []
    for p in paths:
        if p.stat().st_size!=size:
            candidates.append(p)
            continue
        try:
            with (gzip.open(p,"rb") if row["md5_scope"]=="uncompressed_txt" else p.open("rb")) as f:
                match = hashlib.file_digest(f,"md5").hexdigest()==md5
        except (OSError,EOFError):
            match = False
        (complete if match else failed).append(p.resolve())
    parts = [(p, p.stat()) for p in candidates if p.is_file() and p.stat().st_size>0]
    largest = max(parts,key=lambda part:part[1].st_size) if parts else None
    if complete:
        status = "整包已下，MD5 通过"
    elif failed:
        status = "整包 MD5 未通过"
    elif row["assay"]=="3484_60" and (WORK/"agt_decode_region.json").is_file() and (P3/"cis/deCODE__3484_60.tsv.gz").is_file():
        status = "cis 区间已齐，原整包缺"
    elif largest:
        elapsed = now.timestamp()-largest[1].st_mtime
        if row["platform"]=="UKB-PPP":
            status = "浏览器分段，待续下载" if elapsed>180 else "浏览器下载分段"
        elif row["assay"]=="3054_3" and elapsed>180:
            status = "传输中断，已有分段"
        else:
            status = "传输中" if elapsed<=120 else "仅有分段"
    else:
        status = "缺"
    return dict(row,archive_complete=bool(complete),local_status=status,
                largest_partial_bytes=largest[1].st_size if largest else 0,
                local_path=str((complete+failed)[0] if complete or failed else largest[0].resolve() if largest else ""),
                local_mtime=datetime.fromtimestamp(largest[1].st_mtime,now.tzinfo).isoformat(timespec="seconds") if largest else "")


def gb(rows):
    return f'{sum(r["official_bytes"] for r in rows)/1e9:.2f}'


def cell(r):
    ident = r["assay"] if r["platform"]=="deCODE" else f'[{r["assay"].split(":")[2]}]({r["official_url"]})'
    partial = r["largest_partial_bytes"]
    tail = f'（{partial/1e6:.1f} MB）' if partial and not r["archive_complete"] else ""
    return f'{ident} · {r["local_status"]}{tail}'


def make_report(rows, now):
    missing = [r for r in rows if not r["archive_complete"]]
    planned = [r for r in missing if r["planned_use"]!="仅盘点"]
    needed_for_analysis = [r for r in planned if r["local_status"]!="cis 区间已齐，原整包缺"]
    immediate = [r for r in planned if (r["batch"]=="第一批" or r["assay"]=="3054_3") and
                 r["local_status"] in {"缺","传输中断，已有分段","仅有分段","整包 MD5 未通过"}]
    lines = ["# 阶段 2 全部 assay 与人工表单","",
             f"本地核对时间 {now:%Y-%m-%d %H:%M:%S}（北京时间）。范围是 deCODE Ferkingstad 2021 SomaScan 和 Sun 2023 UKB-PPP European (discovery)。每个公开发布 assay 对应一个原始归档。按基因、UniProt 和官方目录交叉匹配。 [deCODE 发布页](https://www.decode.com/summarydata/) · [Ferkingstad ST01](https://doi.org/10.1038/s41588-021-00978-w) · [Sun ST3](https://doi.org/10.1038/s41586-023-06592-6) · [Synapse 欧洲发现集]({SYN}syn51365303)",
             "", "## 归档总量", "",
             "| 平台 | 全部归档 | 总大小 GB | 整包已校验 | 未齐整包 | 未齐归档原始大小 GB |",
             "|---|---:|---:|---:|---:|---:|"]
    for platform in ("deCODE","UKB-PPP","合计"):
        group = [r for r in rows if platform=="合计" or r["platform"]==platform]
        need = [r for r in group if not r["archive_complete"]]
        lines.append(f"| {platform} | {len(group)} | {gb(group)} | {len(group)-len(need)} | {len(need)} | {gb(need)} |")
    lines += ["", f"GB 按十进制计算。未齐整包按发布大小计，未抵扣已传分段。同一文件的多次分段只显示最大一份。现方案所列完整 cis 范围中，**{len(planned)} 份**原始归档未齐，按整包计 **{gb(planned)} GB**。AGT deCODE 已具备所需区间，当前还缺分析输入的归档共 **{len(needed_for_analysis)} 份，{gb(needed_for_analysis)} GB**。 [逐文件完整 assay ID、档名、字节数和 MD5]({CSV}) · [Synapse 官方文件视图]({SYN}syn53038826/tables/)",
              "", "## 16 个基因逐项清单", "", "| 批次 | 基因 | deCODE SeqId 与状态 | UKB-PPP OID 与状态 |", "|---|---|---|---|"]
    for gene,batch in ORDER.items():
        cols = ["<br>".join(cell(r) for r in rows if r["gene"]==gene and r["platform"]==p) or "该版无公开 assay"
                for p in ("deCODE","UKB-PPP")]
        lines.append(f"| {batch} | {gene} | {cols[0]} | {cols[1]} |")
    lines += ["", "现方案只为 HP 3054_3 获取完整统计以做排除最强 SNP 的敏感性。HP 7905_30 以及 HAMP、TF、CP、FGF21 的完整档案供盘点；这五个锚定蛋白用冻结领头 SNP 的 MDE 已归档。AGT deCODE 的 cis 区间已齐。",
              "", "## 第一批与 HP 手动下载", ""]
    for r in immediate:
        url = f' [{r["synapse_id"]}]({r["official_url"]})' if r["platform"]=="UKB-PPP" else ""
        lines.append(f'- **{r["gene"]} {r["platform"]}** {r["archive"]}，{r["official_bytes"]/1e6:.1f} MB。{url}')
    lines += ["", f"上述 {len(immediate)} 份原始归档共 **{gb(immediate)} GB**。如果 SELENOP 浏览器下载仍停在分段，先在浏览器里继续该文件。ITIH1 与 ITIH3 deCODE 的传输状态见表。原始 .txt.gz 和 .tar 保留发布文件名，放入 [work/p3/raw]({RAW})。",
              "", "## deCODE 一次填表", "",
              f"已有可访问的邮件目录时，直接搜索 SeqId。目录失效时，打开 [Ferkingstad 2021 proteomics 表单]({FORM})，一次填写以下字段。本人阅读并确认条款，完成页面验证后点 **Send**。表单按整个发布发放目录链接，收到链接后再筛选具体文件。",
              "", "| 页面字段 | 填写内容 |", "|---|---|",
              "| Name | ［申请人英文全名］ |",
              "| Email | ［申请人可收信的工作邮箱］ |",
              "| Institution | ［所属医院或大学官方英文全称］ |",
              "| Terms | 申请人核对科研用途和原始档案转发条款后勾选 |",
              "", "缺整包的 deCODE 原始文件名可复制备用。", "", "~~~text"]
    lines += [r["archive"] for r in missing if r["platform"]=="deCODE"]
    lines += ["~~~", "", "## UKB-PPP Synapse", "",
              f"使用已有账号打开逐文件链接。公开权限接口对欧洲发现目录及 11 份目标文件均未列出单独的访问要求。匿名可读元数据，下载需账号权限。若登录后仍提示缺下载权限，可把下面整段复制到支持工单。 [UKB-PPP 项目]({SYN}syn51364943) · [下载权限说明]({SYN}syn51364943/discussion/threadId=10927)",
              "", "~~~text",
              "Subject: Download access to UKB-PPP European discovery pQTL summary statistics",
              "", "Name: [Full name]", "Institution: [Official institution name]", "Work email: [Institutional email]",
              "Synapse username: [Synapse username]",
              "Project title: Circulating liver-enriched proteins, left ventricular mass and heart failure",
              "Dataset: UKB-PPP European (discovery), Synapse folder syn51365303.",
              "Requested file IDs: "+", ".join(r["synapse_id"] for r in missing if r["platform"]=="UKB-PPP"),
              "",
              "I am requesting access to aggregate European discovery pQTL summary statistics for a prespecified set of proteins. We will use the cis-region statistics for genetic instrument assessment, two-sample Mendelian randomization, and colocalization with GWAS summary results for left ventricular mass and heart failure. We will report aggregate results, document potential cohort overlap, cite the data release, and comply with its applicable access and use terms.",
              "~~~", "", "申请人信息保留为待填项。"]
    (OUT/REPORT).write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    now = datetime.now(ZoneInfo("Asia/Shanghai"))
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(lambda row:survey(row,now),metadata()))
    with (OUT/CSV).open("w",encoding="utf-8-sig",newline="") as stream:
        writer = csv.DictWriter(stream,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    make_report(rows,now)
