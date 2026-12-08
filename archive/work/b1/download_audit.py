import csv
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo

root=Path("work/b1")
output=Path("outputs/outcome_audit.md")
marker="\n## P1 官方文件重新获取（2026-12-02）\n"
start=datetime.now(ZoneInfo("Asia/Shanghai")).strftime("%Y-%m-%d %H:%M")
data=[
  "用户确认以 GWAS Catalog 重新取得的文件为正式输入，允许 B1 与两份次要结局下载并行。旧的 `GLS.tsv` 和 `GLS.tsv.zip` 退出本研究输入，原件仍在原目录。以下状态更新替代上文的 B1 待启记录。",
  f"\n状态核对时间为北京时间 {start}。",
  "\n| 结局 | 官方索引和源文件 | 下载日期、校验及本地位置 |",
  "|---|---|---|",
]
for name,requested,expected in csv.reader((root/"sources.tsv").open(), delimiter="\t"):
    if not name.startswith("GCST904"):
        continue
    f=root/"inputs"/name
    accession=name.split(".")[0]
    label="LVEF" if accession=="GCST90435261" else "GLS"
    download=root/"logs"/(name+".download.tsv")
    if f.exists() and download.is_file() and download.stat().st_size>0:
        n,d,obtained,md5,sz=download.read_text().strip().split("\t")
        assert (n,md5)==(name,expected) and int(sz)==f.stat().st_size
        status=f'{d} 已下载。MD5 `{md5}` 与 GWAS Catalog 一致。文件大小 {int(sz):,} 字节。传输来源为 `{obtained}`。本地文件 `{f.resolve()}`。'
    else:
        partial=sum(p.stat().st_size for p in (root/"download_parts"/name).glob("*.part"))
        http_source=requested.replace("https://","http://",1)
        status=f'2026-12-02 发起。官方 rsync 传输曾超时，已用官方 HTTP 来源 `{http_source}` 续取并保留 {partial/1e6:.1f} MB 分段。截至本次核对尚未完成，正式本地文件须通过官方 MD5 `{expected}` 校验。'
    data.append(f'| {label} | [{accession} 登记](https://www.ebi.ac.uk/gwas/studies/{accession}) · [GWAS Catalog 源文件]({requested}) | {status} |')
old=output.read_text().split(marker,1)[0].rstrip()
output.write_text(old+"\n"+marker+"\n"+"\n".join(data)+"\n",encoding="utf-8")
