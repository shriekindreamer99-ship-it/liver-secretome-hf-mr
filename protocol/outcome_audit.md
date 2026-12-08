# 第 0 节结局 GWAS 核对表（补丁 P1、P4）

2026-12-02。核对仅使用论文方法、队列名单、发布登记与本地文件来源元数据。

| GWAS | 来源队列 | 族裔 | 有无欧洲人单独汇总统计 | UKB 影像子集 | 与 Haas 肝脂肪 GWAS 人群重叠 |
|---|---|---|---|---|---|
| LV mass 原登记 GCST90244711 | Khurshid 2023，UKB 心脏 MRI，未指数化 LV mass，43,230 人 | 多祖源，以欧洲遗传祖裔为主 | 本研究公开登记未见未指数化 LV mass 的独立欧洲版。39,187 人欧洲敏感性分析对应 LVMI | 是 | 同一 UKB 影像项目。研究分析样本不同，个体交集和比例未公开，无法排除重叠 |
| LV mass P4 首选 GCST90797578 | Nicholls 2026，UKB 心脏 MRI，未指数化 LV mass，单性状，56,204 人 | 欧洲遗传祖裔 | 是，该登记即欧洲版，GRCh38 | 是 | 同一 UKB 影像项目。个体交集和比例未公开，无法排除重叠 |
| 肝脂肪 GCST90029073 | Haas 2021，UKB 腹部 MRI，32,974 人 | 欧洲遗传祖裔 | 是，该登记即限制于欧洲祖裔的分析 | 是 | —，重叠核对的参照 |
| LVEF GCST90435261 | Tadros 2025，UKB 心脏 MRI，单性状，36,083 人 | 登记为欧洲或未报告 | 登记文件为欧洲或未报告合并样本，未见额外纯欧洲文件 | 是 | 同一 UKB 影像项目，交集人数未公布，无法排除重叠 |
| GLS GCST90435266 | Tadros 2025，UKB 心脏 MRI，单性状，35,052 人 | 登记为欧洲或未报告 | 登记文件为欧洲或未报告合并样本，未见额外纯欧洲文件 | 是 | 同一 UKB 影像项目，交集人数未公布，无法排除重叠 |
| HF HERMES2_GWAS_HF_EUR | Henry 2025，HERMES2 全因 HF 欧裔荟萃，含 UKB、deCODE、FinnGen R3 等 | 欧洲 | 是，139,533 病例、1,568,809 对照 | 荟萃纳入 UKB 一般队列 | P1 影像配对不适用。与肝脂肪样本可经 UKB 部分重叠，个体交集未知 |
| HF 敏感性 FinnGen R12 I9_HEARTFAIL | FinnGen 队列，37,653 病例、462,695 对照 | 芬兰 | 芬兰单队列发布 | 否 | 按来源队列判定无 |
| 高血压性心脏病 FinnGen R12 I9_HYPTENSHD | FinnGen 队列，11,728 病例、345,634 对照 | 芬兰 | 芬兰单队列发布 | 否 | 按来源队列判定无 |
| P2 备份暴露 FinnGen R13 NAFLD | FinnGen 登记性非酒精性脂肪肝，3,943 病例、496,243 对照 | 芬兰 | 芬兰单队列发布 | 否 | 与 Haas 数据及任一 UKB LV mass GWAS 按来源队列判定无 |

## 判定依据

- UKB 官方影像协议在同一次影像访视先采心脏 MRI、再采腹部 MRI。Haas 与两项 LV mass GWAS 使用同一母项目下按各自表型、QC 和人群条件筛选的分析样本。可确认同源，无法用公开资料核实交集人数，也不能从总样本量推定整批相同。 [UKB 影像协议](https://community.ukbiobank.ac.uk/hc/en-gb/articles/24618819821981-Imaging-Data) · [Haas 方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903759/) · [Khurshid 登记](https://www.ebi.ac.uk/gwas/studies/GCST90244711)
- P4 将可获得的欧洲遗传祖裔单性状未指数化 CMR LV mass 设为正式主结局 `GCST90797578`。保留 `GCST90244711` 的来源及多祖源状态作为可选方案的登记记录，若在预先指定的对照中使用该混合祖裔数据，报告族裔不匹配并分别复算 LD 相关矩阵 IVW 和严格去相关 IVW。Khurshid 的欧洲敏感性分析针对指数化 LVMI，表型与本项目锁定值不同。Nicholls 的常见变异 GWAS 有 MAF >1% 门槛。若极低频的 HAMP 工具在结局侧无法匹配，记录为不可估计。 [Nicholls 方法](https://www.nature.com/articles/s41467-026-69982-0) · [Nicholls 登记](https://www.ebi.ac.uk/gwas/studies/GCST90797578) · [Khurshid 方法](https://www.nature.com/articles/s41467-023-37173-w)
- FinnGen R13 的正式 phenocode 为 `NAFLD`，其表型为登记性非酒精性脂肪肝。备份检验评估疾病遗传易感性，Haas 检验评估连续影像肝脂肪。门槛分别判定，效应尺度及数值不合并。选 R13 是同一终点在更新发布中有更多病例（R12 为 3,504）。 [FinnGen R13 manifest](https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_manifest.tsv) · [NAFLD 表型定义](https://r13.risteys.finngen.fi/endpoints/NAFLD)
- HERMES2 欧洲版全因 HF 的队列表中，deCODE 为 20,189 病例、347,165 对照，UKB 为 11,903 病例、396,512 对照，另含 FinnGen R3。deCODE pQTL 与该 HF 结局共享来源队列，个体交集未公布。依 P5 逐对记录真实队列来源。 [HERMES2 论文及补充队列表](https://doi.org/10.1038/s41588-024-02064-3) · [HERMES 队列名录](https://www.hermesconsortium.org/members/)
- LVEF 和 GLS 的登记明确给出表型、样本量、GRCh37 与效应文件名。两项分析分别使用登记的单性状文件。 [LVEF 登记](https://www.ebi.ac.uk/gwas/studies/GCST90435261) · [GLS 登记](https://www.ebi.ac.uk/gwas/studies/GCST90435266) · [Tadros 方法](https://doi.org/10.1038/s41588-025-02087-4)

## 已有本地文件对应核对

| 项目 | 公开登记文件及 MD5 | 本地来源核验 |
|---|---|---|
| LVEF | `GCST90435261.tsv.gz`，`6d3653feedc3ce03f368986533be9cc7` | 已搜索本地下载目录、桌面、项目目录及已挂载卷。未定位到可归属该编号的 LVEF 文件或伴随来源记录 |
| GLS | `GCST90435266.tsv.gz`，`62e025e85756ab41e34e21df1ad6e71e` | 下载目录存在 `GLS.tsv` 与 `GLS.tsv.zip`。本地元数据未提供登记号、原始下载链接或可独立匹配的校验值。现有文件的对应关系待核 |

本地原件检查限于路径、文件系统属性及来源记录。没有打开变异统计表或读取其内容。

- [x] 影像来源、祖裔、欧洲单独统计及样本重叠风险已逐项判断。
- [ ] LVEF 和 GLS 的已有本地文件与登记编号的对应关系已核实。

**P1 结论为登记核对完成，原有本地文件对应关系未核实。B1 状态为待启。**

## P1 官方文件重新获取（2026-12-02）

用户确认以 GWAS Catalog 重新取得的文件为正式输入，允许 B1 与两份次要结局下载并行。旧的 `GLS.tsv` 和 `GLS.tsv.zip` 退出本研究输入，原件仍在原目录。以下状态更新替代上文的 B1 待启记录。

状态核对时间为北京时间 2026-12-02 22:00。

| 结局 | 官方索引和源文件 | 下载日期、校验及本地位置 |
|---|---|---|
| LVEF | [GCST90435261 登记](https://www.ebi.ac.uk/gwas/studies/GCST90435261) · [GWAS Catalog 源文件](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90435001-GCST90436000/GCST90435261/GCST90435261.tsv.gz) | 2026-12-02 已下载。MD5 `6d3653feedc3ce03f368986533be9cc7` 与 GWAS Catalog 一致。文件大小 255,714,700 字节。传输来源为 `http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90435001-GCST90436000/GCST90435261/GCST90435261.tsv.gz`。本地文件 `work/b1/inputs/GCST90435261.tsv.gz`。 |
| GLS | [GCST90435266 登记](https://www.ebi.ac.uk/gwas/studies/GCST90435266) · [GWAS Catalog 源文件](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90435001-GCST90436000/GCST90435266/GCST90435266.tsv.gz) | 2026-12-02 已下载。MD5 `62e025e85756ab41e34e21df1ad6e71e` 与 GWAS Catalog 一致。文件大小 255,835,651 字节。传输来源为 `http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90435001-GCST90436000/GCST90435266/GCST90435266.tsv.gz`。本地文件 `work/b1/inputs/GCST90435266.tsv.gz`。 |
