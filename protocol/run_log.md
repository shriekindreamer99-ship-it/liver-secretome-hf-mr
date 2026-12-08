# 运行日志

| 日期 | 阶段 | 结果 |
|---|---|---|
| 2026-12-02 | A1 | HPA v26.0 归档下载，客观筛出 141 个 |
| 2026-12-02 | A2 | 7 个锚定基因与客观名单全部重合 |
| 2026-12-02 | A3 | 并集 141 个。SHA-256 `661e6c34257546bc5bee85728f9a731977536ef85352e26c9df0a7231763a7a6` |
| 2026-12-02 | A4 | deCODE 确认 98 个，UKB-PPP 确认 78 个，两平台均确认 64 个，去重 112 个 |
| 2026-12-02 | A5 | 5 个已确认仅有肝脏 eQTL，1 个 eQTL 已确认但 pQTL 尚待核验，12 个已确认两者均无 |
| 2026-12-02 | A6 | 主检验池 112–124，判定 Go。阶段 B 未启动 |

## 暴露版本与文件

| 来源 | 本次实际输入 |
|---|---|
| HPA | v26.0，`proteinatlas.tsv.zip`，2026-12-02 下载。SHA-256 `10a737f01ee0bf87bed25a7aefa50d979ea450b4ba87275e0231621783eea064`。 [归档下载](https://v26.proteinatlas.org/download/proteinatlas.tsv.zip) |
| deCODE | Ferkingstad 2021，SomaScan v4，GRCh38。补充 ST01/ST02，以及全量文件 `8288_27_APOH_b2_Glycoprotein_I.txt.gz`、`4261_55_PON1_paraoxonase_1.txt.gz` 的 cis 区域。 [原始研究](https://doi.org/10.1038/s41588-021-00978-w) · [官方发布页](https://www.decode.com/summarydata/) |
| UKB-PPP | Sun 2023，Olink Explore 3072，EUR discovery，GRCh38。补充 ST3（assay）、ST9（边际 beta、SE、P）。 [原始研究](https://doi.org/10.1038/s41586-023-06592-6) · [全量访问说明](https://registry.opendata.aws/ukbppp/) |
| GTEx | v8 GRCh38，`GTEx_Analysis_v8_eQTL.tar` 中的 `Liver.v8.egenes.txt.gz` 和 `Liver.v8.signif_variant_gene_pairs.txt.gz`。 [GTEx 下载页](https://gtexportal.org/home/downloads/adult-gtex) |
| LD 与变异注释 | IGSR/NYGC 30× GRCh38，`20220422_3202_phased_SNV_INDEL_SV`，chrX 使用同目录的 v2。以 Phase 3 标签限定 503 名 EUR（CEU、FIN、GBR、IBS、TSI）。VEP 116，按坐标、等位基因和 Ensembl 编码基因注释。 [IGSR VCF 目录](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) · [VEP](https://rest.ensembl.org/documentation/info/vep_region_post) |

## 结局表登记资料

只用了论文方法、数据登记和发布清单的元数据，未读取 GWAS 结局汇总统计。选定的登记版本如下。

| 项目 | 登记版本 | 样本量、族裔和 UKB |
|---|---|---|
| 原始 LV mass | Khurshid 2023，GCST90244711，CMR 未指数化质量 | 43,230，多祖源，以欧洲为主，含 UKB。 [论文](https://www.nature.com/articles/s41467-023-37173-w) · [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90244711) |
| 主要 HF | Henry 2025，HERMES2_GWAS_HF_EUR，all-cause HF | 139,533 病例、1,568,809 对照，共 1,708,342，欧洲，含 UKB。 [论文](https://doi.org/10.1038/s41588-024-02064-3) · [数据门户](https://kp4cd.org/index.php/node/1560) |
| HF 敏感性 | FinnGen R12 I9_HEARTFAIL，Heart failure, strict | 37,653 病例、462,695 对照，共 500,348，芬兰，无 UKB。 [R12 manifest](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv) |
| LVEF | Tadros 2025，GCST90435261，单性状 | 36,083，欧洲或未报告，含 UKB。本地输入对应关系待核。 [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90435261) |
| GLS | Tadros 2025，GCST90435266，单性状 | 35,052，欧洲或未报告，含 UKB。本地 `GLS.tsv` 文件名不足以确认同一版本。 [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90435266) |
| 高血压性心脏病 | FinnGen R12 I9_HYPTENSHD | 11,728 病例、345,634 对照，共 357,362，芬兰，无 UKB。 [R12 manifest](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv) |
| 肝脂肪 | Haas 2021，GCST90029073 | 32,974，欧洲，含 UKB。本机文件名带对应登记号。 [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903759/) · [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90029073) |

## 筛查细节

- HPA 池以 Ensembl ID 锁定。平台按编码基因、UniProt 和基因位置匹配，MST1 的 HPA UniProt 字段为空，使用 NCBI Gene 4485 和 UKB-PPP ST3 的坐标确认 P26927。 [NCBI Gene MST1](https://www.ncbi.nlm.nih.gov/gene/4485)
- cis 蛋白工具取基因起止各加 1 Mb，经双等位 SNP、P < 5e-8、F > 10 及参考匹配后，按边际 P 贪心 LD 筛选。同平台多 assay 分别筛选，平台表展示 lead P 最小的可用 assay。变异审计保留各 assay 的判定。
- LD 为 EUR 基因型剂量之间的 Pearson r²。chrX 非 PAR 区单倍体按 0/2 编码。每对保留 SNP 均复核严格小于当档阈值。没有增加 MAF 阈值。
- 数值范围内可存储的 P 写入 p 字段，极小 P 以负 log₁₀P 记录。deCODE ST02 使用边际 beta 和同模型边际 P。若只有边际 P，则把正态等价 Z² 标为近似 F，并保留 SE 空值。

## 补丁 P（2026-12-02，查看 B1 GWAS 之前）

| 日期 | 条款 | 锁定记录 |
|---|---|---|
| 2026-12-02 | P1 / P4 | 见 [第 0 节结局核对](outcome_audit.md)。P4 采用欧洲遗传祖裔的未指数化 CMR LV mass `GCST90797578`（56,204 人）。原登记 `GCST90244711` 仍记录为多祖源。已核公开登记，已有 LVEF、GLS 文件的来源对应关系未完成 |
| 2026-12-02 | P2 | Haas 肝脂肪与正式 LV mass 均来自 UKB 影像项目，个体交集无法排除，锁定“两套门槛”分支。备份暴露为 FinnGen `NAFLD` R13（3,943 病例、496,243 对照）。两次 MR 使用同一正式 LV mass 结局 |
| 2026-12-02 | P5 | [样本重叠表](sample_overlap.md) 随补丁存档。HERMES2 欧洲 HF 包含 deCODE 和 UKB，前者参加该荟萃已核，实际个体交集未知 |
| 2026-12-02 | B1 | 规则已锁定。P1 的已有本地文件登记对应仍待核，B1 未启动，未打开结局 GWAS |
| 2026-12-02 | P3 / P7 / P8 / C | 暂定范围 112 个主检验池和 5 个补充池。依 P9 的具体执行顺序，B 门槛完成后、C 开始前，统一运行 P3 与 P8、执行 P7 并冻结最终归池及 FDR 家族大小 |

### P2 锁定门槛

Haas MRI 肝脂肪 → LV mass 的 B1 结果标为“探索性”。备份用 FinnGen `NAFLD` R13 → 同一 LV mass，无 UKB 影像样本，按相同门槛作独立来源的备份检验。每套达到 IVW P < 0.05 且加权中位数与 IVW 方向一致时，该套才算有信号。两套均有信号才保留肝脂肪轴并按原清单开展 B3，后续保留 F2。只有一套有信号或两套均无信号时，判定门槛无信号并删除肝脂肪介导层与 F2。若因工具数量或数据缺失不能完成某种估计，逐项注明不可评估，不能视为满足两套通过条件。 [FinnGen R13 发布清单](https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_manifest.tsv)

如以后有样本名单或可信的提供方记录，能在查看 B1 结果前证明完全无重叠，则执行原单套门槛。当前采用上述重叠未排除分支。

P4 的常规 LD 参考采用 1000 Genomes EUR，与正式欧洲祖裔 LV mass 和主要欧洲暴露对齐。冰岛、芬兰人群的局部 LD 可能不同，逐对登记。如使用多祖源原登记数据作比较，额外报告 EUR 相关矩阵下的估计及严格去相关估计，并记录 EUR 参考对混合样本的适用边界。P8 的宽泛文字与 P9 的顺序存在冲突，当前以 P9 明确列出的 B 门槛例外理解，C 阶段结局分析须在 P3、P8 完成及最终 FDR 家族冻结后开始。

## P1 文件来源确认与 P2b（2026-12-02，B1 跑前锁定）

LVEF 和 GLS 的正式输入从 GWAS Catalog 重新取得，来源、日期、发布 MD5 与校验状态写入 `outcome_audit.md`。原有 `GLS.tsv` 停用并保留原件。两份次要结局文件的下载与 B1 并行。

B1 固定两套配对。Haas `GCST90029073`（探索性）及 FinnGen R13 `NAFLD`（备份）分别对欧洲祖裔未指数化 LV mass `GCST90797578`。沿用门槛 IVW 双侧 P < 0.05 且加权中位数与 IVW 方向一致。

- FinnGen 备份以实际通过等位基因协调的独立 SNP 计数。少于 3 个或条件 F < 10 时判为不可判定。B1 是单暴露 MR，多变量条件 F 无定义。此处将单暴露下联合第一阶段的汇总近似 F 用于强度门槛，按 `beta' [diag(SE) R diag(SE)]^-1 beta / k` 计算，其中 R 为效应等位基因对齐的 LD 相关矩阵。另报每 SNP F = (beta/SE)^2、最小 F 和平均 F。
- B2 两套均通过则保留肝脂肪轴并启动 B3。Haas 通过且备份工具充足但未通过，判无信号，删除肝脂肪介导层及 F2。Haas 通过且备份不可判定，保留探索性结果，暂停并交由用户决策。Haas 未通过则判无信号。所有情形均汇报协调后工具数和 F。
- 本次单暴露工具按全基因组显著性 P < 5e-8、单 SNP F > 10、双等位 SNP 筛选，以 NYGC 1000 Genomes 30× 503 EUR 参考按暴露 P 贪心 clump（±10 Mb，r² < 0.001）。预先排除参考缺失或 EUR 单态 SNP、无法唯一协调的等位基因及未能可靠定向的回文 SNP，不使用代理。每套报告普通 IVW、加权中位数、MR-Egger 及未能估计的方法。主 IVW 使用乘性随机效应并保留固定效应方差下限。FinnGen 另用该面板原样本的 FIN 亚组复核第一阶段强度与 LD，主门槛沿用锁定的 503 EUR 面板。

B1 的固定执行细节为坐标加等位基因匹配，Haas 的 GRCh37 位点用 UCSC 链转至 GRCh38。回文位点要求暴露与协调后的结局 EAF 与 0.5 均至少相差 0.08，两者 EAF 差不超过 0.15，且反向配对至少多出 0.10 的 EAF 差。IVW 与 MR-Egger 用 TwoSampleMR，weighted median 的 bootstrap 为 10,000 次，固定随机种子 20261202。单 SNP 只报告 Wald 估计。仅在未查看结果的本段记录上述实现。

## 阶段 B 实际运行（2026-12-02）

| 日期 | 阶段 | 结果 |
|---|---|---|
| 2026-12-02 | B1 Haas | LD 筛选 9 个，协调后 7 个。联合第一阶段近似 F 156.52，IVW β −0.04622（95% CI −0.1200 至 0.02757），P=0.21997。加权中位数同向。探索性 |
| 2026-12-02 | B1 FinnGen R13 NAFLD | LD 筛选 9 个，协调后 9 个。联合第一阶段近似 F 83.28（FIN 亚组 81.70），IVW β −0.009695（95% CI −0.04572 至 0.02633），P=0.59784。加权中位数同向，备份工具强度和工具数均超过门槛 |
| 2026-12-02 | B2 | 两套 IVW 均未达到锁定门槛，按 P2b 判为无信号。肝脂肪介导层与 F2 自后续分析范围移除 |
| 2026-12-02 | B3 | 未触发。C 仍待 P3、P7 与 P8 门槛 |

正式结局采用 GWAS Catalog `GCST90797578` 的 GRCh38 harmonised 发布文件，使用其 TBI 索引按位点提取并复核。Haas 来源为本机 `ebi-a-GCST90029073.vcf.gz`（MD5 `39f72d62297f4caf7b1550e632cb84e4`）。FinnGen R13 完整下载与官方对象 MD5 `05ed55761896cdac9bd192ac59952c45` 一致。LV mass 登记样本量 56,204，实际纳入 16 条 SNP 记录均为 N=56,210。MR 使用逐位点 beta 和 SE。详细结果见 [门槛报告](gate_summary.md)。 [LV mass 登记](https://www.ebi.ac.uk/gwas/studies/GCST90797578) · [FinnGen R13 发布清单](https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_manifest.tsv)

## 阶段 B 收尾与 C1 跑前锁定（2026-12-02）

- **B2 正式判定为「无信号」**。B3、肝脂肪介导层与 F2 移出后续范围。阶段 F 仅保留探索性 F1，对比 GTEx v8 同一基因、同一 SNP、同一效应等位基因在肝脏与左心室的 eQTL 方向。写作口径为“遗传预测的肝脂肪与 LV mass 未见显著关联”。报告 Haas 的宽置信区间与可能的样本重叠，同时说明 Haas 为 MRI 肝脂肪表型单位、FinnGen R13 为 NAFLD log-odds 单位。分泌蛋白假说由后续蛋白分析单独评估。
- **P3 与 P8**。复用锁定版本、GRCh38 编码基因边界上下游各 1 Mb、P < 5e-8、F > 10 与 EUR LD 参考。按 assay 使用完整统计独立复算 r² < 0.1 和 r² < 0.001 的工具数，并核查逐变异 beta、SE、MAF 和 N。P8 的 12 个待定基因必须在运行任何「蛋白 → 结局」MR 前完成归池。有合格 cis-pQTL 进主池。若确认两个平台均无可用 cis-pQTL，再按 GTEx 肝脏 eQTL 锁定阈值进入补充池或排除。平台实测但完整文件缺失时保留待核状态。完成 P3 后按完整统计重数，最终主池少于 10 个则暂停回报。
- **P7 与启动许可**。定池与 FDR 家族锁定后完成全量 lead SNP 的同基因错义标记与平台风险核查。P3、P8、P7 都须存档。启动 C1 前回报最终主池、补充池和两个主要结局的 FDR 家族大小，等待用户确认。启动前无蛋白结局 MR。
- **C1、C2 与 C4**。欧洲祖裔 LV mass `GCST90797578` 与 HERMES2 欧洲祖裔 HF 为并列主要结局。两者各自做 BH FDR < 0.05，每个家族大小均为最终主池蛋白数。每个蛋白每个主要结局仅贡献一个预设主分析 P 值。不可估计项在结果表保留缺失标记，BH 使用固定家族大小，完整保留分母。结果表并列展示两组校正值。归池和家族大小冻结后不因结果更改。FinnGen R12 `I9_HEARTFAIL` 与 C1 同阶段运行。对 HERMES2 的 FDR 通过蛋白，使用相同暴露 assay、等位基因方向及暴露单位，并在 HF log-odds 尺度比较。操作上要求 FinnGen 点估计与 HERMES2 同号且落在 HERMES2 的 95% CI 内。FinnGen P 无显著性要求。无法估计的配对标为无法判定。次要结局 LVEF、GLS 须经 GWAS Catalog 对应文件的 MD5 校验后并入。FinnGen 高血压性心脏病为次要结局。

### C1 前资料审计进度（2026-12-02）

本机已取得 APOH、PON1 各两平台的完整 cis 输入。deCODE 两个 assay 已按锁定规则复算。两份 UKB-PPP 文件已匹配 Synapse 登记 MD5，工具复算状态见资料审计。余下 deCODE 130 个 assay 需按发布方表单取得邮件下载链接，余下 UKB-PPP 89 个 assay 需 Synapse 下载权限。这里的 assay 数包含阶段 A 暂定主池及 P8 所需测试，单个蛋白可有多个 assay。P8 的 12 个待定基因均保留待核，其中 IL27 已有合格肝脏 eQTL。正式 Go/No-Go、两池规模与 FDR 家族待完整数据复点，C1、C4 保持待启。 [资料审计](p3_p8_p7_audit.md) · [逐 assay 文件清单](p3_assay_manifest.csv)

P7 核对现有 lead 的靶基因错义注释并存档。HP 标为单平台、需谨慎。对 HP 预设最强 SNP 敏感性为从同 assay 已锁工具列表删去该 SNP。删后按实际工具数选择方法或标无法估计，代理工具不补入。当前 rs217184 及其余正式 lead 待完整统计复核。 [P7 审计表](p7_lead_variant_audit.csv)

### deCODE 官方下载（2026-12-02）

用户提供的授权目录与剩余 130 个 assay 全部对应，官网登记压缩文件共 123.92 GB。已启动队列，先取 P8 的 11 个 assay，随后处理 P7 相关的锚定蛋白和其余主池。逐文件核对官网压缩长度，并按官方校验文件指明的对象核对 MD5。官方 MD5 对应解压后的文本时，保留原始压缩归档并对解压流校验。校验通过后才纳入完整 cis 提取。核对日期、来源和状态逐份记录。 [deCODE 下载进度](decode_download_audit.csv) · [deCODE 官方发布页](https://www.decode.com/summarydata/)

### P8 首批文件核验（2026-12-02）

从用户下载至接收目录的原始归档完成 P8 全部 15 个 assay 校验。11 份 deCODE 完整文件的大小与目录登记一致，解压文本的 MD5 与官方校验文件一致。4 份 UKB-PPP 的原始 TAR MD5 逐一对应到 Synapse 欧洲 discovery 文件。各 assay 的 GRCh38 cis 窗口已提取，beta、SE、MAF、N 与 P 均进入字段核查。历史命令行传输单独记载，P8 以本次源文件核验为准。 [P8 归档校验](p8_archive_verification.csv)

### P8 归池结果（2026-12-02）

P8 的 12 个基因已按完整 cis 统计和锁定的 503 人 EUR LD 参考分池。主池新增 ALB、C4BPB、COLEC10、IL27、SERPINA6 共 5 个，补充池无新增。ANGPTL8、APOC2、CPN1、FGB、GDF2、HPX、OIT3 的已测平台没有满足锁定阈值的工具，肝脏 eQTL 也未过阈值，排除。IL27 有达标蛋白工具，按主池计一次。两档工具数和原 assay 已存档。

按当前证据暂计主池 117 个、补充池 5 个。原主池仍有 deCODE 119 个和 UKB-PPP 85 个 assay 的完整统计待补。全池 Go/No-Go 复点和正式 BH 家族待 P3 全量核查，C1 和 C4 保持待启并等待确认。 [P8 归池表](p8_pool_assignment.csv) · [C1 跑前审计](p3_p8_p7_audit.md)

## C1 两阶段方案锁定（2026-12-02）

**跑前修订，先于任何蛋白 → 结局结果。** 本节替代此前 C1 启动前补齐全池 P3 完整统计的安排。其余完整统计批量下载已暂停，共 deCODE 119 个、UKB-PPP 85 个 assay。完整归档和已有传输分段均保留。后续按阶段 2 入选名单按需取得完整 cis 数据。

- **冻结基因池和工具。** 主池 117 个，为阶段 A 已确认的 112 个与 P8 新增的 ALB、C4BPB、COLEC10、IL27、SERPINA6。补充池固定为 5 个，即 APOC4、LIPC、MASP2、ORM2、PROZ。主池每基因冻结一个已确认的领头 cis-pQTL。阶段 A 沿用原首选平台和已存档的 lead，其中 APOH 使用阶段 A 已采用的完整统计 lead。P8 使用完整 cis 核对所得的 lead。冻结清单 SHA-256 为 `cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030`。 [阶段 1 冻结工具表](c1_stage1_leads.csv) · [补充池来源](iv_eqtl_fallback.csv)
- **阶段 1 筛选。** 以同一锁定 lead 分别对 LV mass `GCST90797578` 和 HERMES2 欧洲 HF 做 Wald ratio。采用 TwoSampleMR 0.7.4 的一阶标准误 `SE_outcome / abs(beta_exposure)`。97 个 lead 的暴露侧发表表格未提供 SE，原字段留空，既有强度记录按暴露来源保留。等位基因协调失败或固定 SNP 缺失者保留为不可估计。LV mass 和 HF 各自进行 BH 校正，每个 FDR 家族大小固定为 **117**，缺失项保留在固定分母中。补充池单列。
- **C4 并行。** 用同一 lead 对 FinnGen R12 `I9_HEARTFAIL` 做敏感性分析，与 HERMES2 保持一致的暴露单位和等位基因方向。在 HF log-odds 尺度上，方向一致要求 FinnGen 点估计与 HERMES2 同号且落在 HERMES2 的 95% CI 内。FinnGen P 值按原规则报告，阈值采用上述方向和区间判定。
- **阶段 2 入场与分析。** 取任一主要结局 BH FDR < 0.05 的蛋白，与仍在池中的 6 个锚定基因 CP、FGF21、HAMP、HP、SELENOP、TF 取并集。完整 cis 数据按该并集获取；用可用工具开展多 SNP 广义 IVW、共定位、GTEx 肝脏 eQTL 来源核对及 MDE。HP 另做固定工具列表去最强 SNP 的敏感性分析。HAMP 沿用单工具 Wald 与 MDE，出现 MR 信号时尝试共定位。
- **启动状态。** 等待用户确认最终主池 117、补充池 5 以及 LV mass、HF 各 117 个检验的 BH 家族。当前尚无 C1 阶段 1 或 C4 蛋白结局结果。

### C1 阶段 1 授权与运行细则（2026-12-03）

用户已确认按主池 117、补充池 5 及两个主要结局各 117 的 BH 家族启动阶段 1，并行完成 C4。首选工具的 SHA-256 已核对。补充池维持原来五个基因，阶段 1 仅执行主池的三套单工具估计。

首次提取阶段 1 结局位点前锁定协调规则。GRCh38 结局按染色体、坐标和双等位基因匹配。HERMES2 Pheno1 为原发布 GRCh37，使用 UCSC GRCh38→GRCh37 链和唯一位置映射，并按链的方向转换等位基因。遇非回文位点，允许可唯一识别的互补等位基因，原位点与等位基因保留在审计表。回文位点沿用 B1 的等位基因频率规则。优先用冻结文件中的暴露 EAF，缺失时用同位点 503 人 EUR 参考中与暴露效应等位基因对齐的频率。若暴露频率或结局频率缺失、任一频率离 0.5 小于 0.08、最近方向的频率差超过 0.15、两个方向的频率差相差小于 0.10，或频率支持方向与坐标等位基因不符，则记不可估计。每个蛋白只对固定 lead 检验，缺失或歧义保留缺失，不引入代理。阶段 2 按两主结局 BH 或预定锚定名单确定入选。

### C1 阶段 1 与 C4 实际运行（2026-12-03）

- HERMES2 采用欧洲全因 HF Pheno1，文件 MD5 `8f69640969a3990fbc812facb241d961` 与发布校验一致。UCSC hg38→hg19 链 SHA-256 `e3a42338508eee1fa55ab8d0f70054079a3e84ed8c41984ffbf87b5b584d0838`。117 个 lead 均唯一映射。独立逐行扫描在已锁坐标复现所有 100 条索引提取行。
- LV mass 使用官方 `GCST90797578.h.tsv.gz`，索引 SHA-256 `dae3700cb8f1e45fa0bb47dbeccf30b9c6f016df419a9182a7553c7184e85b95`。FinnGen 使用 `finngen_R12_I9_HEARTFAIL.gz`，索引 MD5 与官方 GCS 头部一致，SHA-256 `38686c43c1e40966a55de5d34b6fbe01d1a2a5d07d47a8ce2e975cb86abb1ff5`。116 个不同冻结 GRCh38 坐标中，两结局各检出 111 个。按索引取数，验证 HTTP 206、范围长度和 BGZF CRC。LV mass 可估计位点均报 N=56,210，登记为 56,204。 [LV mass 发布目录](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90797001-GCST90798000/GCST90797578/harmonised/) · [FinnGen R12 发布清单](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv)
- Wald 可估计数为 LV mass 109、HERMES2 HF 98、FinnGen R12 HF 108。LV mass 和 HERMES2 分别有 6 个蛋白通过各自 BH 家族阈值，ITIH3 在两个主要结局均通过。HERMES2 的 6 个 FDR 通过蛋白中，ITIH3 与 SELENOP 满足预设 FinnGen 同号和置信区间判据，其余 4 个未达一致性判据。
- 两主要结局 FDR 通过蛋白去重为 11 个，与 6 个锚定基因取并集为阶段 2 的 16 个入选基因。阶段 2 记录为已形成名单。 [阶段 1 总结](c1_stage1_summary.md) · [阶段 2 入选名单](c1_stage2_entry.csv)

### 阶段 2 追加执行指令（2026-12-03）

阶段 2 入选的 16 个蛋白继续以已存档名单为准。第一批依次列为 SELENOP、ITIH3、ITIH1、APOH、AGT。第二批为 LEAP2、NPW。第三批为 LPA、MST1、C2、APOA2。跟进分析按批次推进。

HAMP、TF、CP、HP、FGF21 的 MDE 使用阶段 1 冻结的领头 SNP。五者中仅 HP 取得完整 cis 统计，用于从锁定工具中排除最强 SNP 的敏感性。HP 采用 `3054_3`，与冻结领头 SNP 来源一致。SELENOP 单独报告领头 SNP 的错义标记、方向、已核平台覆盖及与 HERMES2 HF 的 UKB 样本重叠。

原方案未指定 MDE 的检验水准和目标效能，本次采用双侧 α=0.05、80% 功效。有逐位点结局 SE 时用一阶 Wald SE 校准 MDE。另列按样本量和暴露 R² 推得的参考值。固定 SNP 缺失时将样本量公式结果标为规划参考，实测 MDE 和 95% CI 留空。分批工具选择和主池及 BH 家族沿用既定方案。

### 阶段 2 第一批执行记录（2026-12-03）

保存 SELENOP 补报、五个锚定蛋白的 15 行 MDE、APOH 两平台及 AGT deCODE 跟进结果。APOH deCODE 官方未压缩文本 MD5 已复核为 `021e8f01d1c3c38dd67ba24ede9802e7`，UKB-PPP 对应 Synapse `syn51471179`。AGT 官方传输覆盖所需区间，两侧变异坐标为 229690694 和 231745646，区间左起原始前缀 SHA-256 记于 `work/c2/agt_decode_region.json`。阶段 1 冻结表 SHA-256 仍为 `cd99cb4574028f27977eb5de84c051a5d957e752967281dbb181bce18bd2f030`。

首轮 deCODE 传输分别取得 ITIH3 186,023,366 字节、ITIH1 189,626,979 字节、HP 175,005,639 字节、AGT 190,596,862 字节，耗尽本轮 660 秒。发布站点针对指定的起止 Range 返回 HTTP 200。保留已接收分段并对 ITIH3、ITIH1 和 HP 发起长时重试。四份待获取的 UKB-PPP 档案需要 Synapse 授权。第二、三批保持排队。 [执行记录和数据来源](c2_execution_status.md)

### 完整归档验收后续跑（2026-12-03）

用户提供的 25 份归档均通过官方字节数与 MD5 验收。按既定分批，使用其中 19 个 assay 做完整 cis 统计或 HP 排除领头变异的分析。其余 6 个 assay 保留作数据归档。在现有基因 ±1 Mb 选工具窗口之外读取额外 500 kb 统计，以覆盖临近边界的 ±500 kb 共定位窗口。各 assay 的边际效应、平台、数据指纹和材料来源单独登记。

HP 3054_3 有多个发表 −log10(P) 为 Inf 的变异。为落实预先指定的排除敏感性，HP 的并列位点用同一发布的 (beta/SE)² 定序。最高值为冻结的 rs217184（F=11,919）。先按暴露侧统计和 EUR LD 得到两套完整工具，再从每套中移除 rs217184。此规则记录于 HP 估计前。五个锚定蛋白的领头 SNP MDE 保持已归档值。


### 阶段 2 三批结果归档（2026-12-03）

按三批完成 11 个蛋白、18 个 assay 的主要结局与 FinnGen HF 分析。主跟进表含 108 个 assay–模型–结局组合，另有 HP 去 rs217184 的 6 个组合。APOA2 deCODE 无达标 cis 工具，其 6 个组合留空。共完成 54 个心脏结局和 18 个肝脏共定位，F1 同位点核对覆盖 11 个蛋白。APOH 与 MST1 分别在两个平台达到 HERMES2 PP.H4>0.8。肝脏共定位无通过项。

C2 UKB-PPP 对 HERMES2 有 10,307 个匹配 SNP，coloc.abf 将 p1 和 p2 自动设为 1/10,308。有效先验已逐行输出。C2 完整统计的共定位中心为 GRCh38 chr6:31736634，阶段 1 固定位点 rs3094662 在该 ±500 kb 窗口之外。完整阶段 2 对 deCODE −log10(P)=Inf 的并列位点用暴露 Wald F 定序，复算理由见偏离日志。原 117 个首选工具与 16 个入选蛋白清单的 SHA-256 已复核。 [结果与方法](c2_execution_status.md) · [证据阶梯](evidence_ladder.csv)

### 最终补充、复核与冻结（2026-12-03）

- 54 次心脏结局共定位逐行复核 PP.H0–H4 和有效先验，归档 4 次共享、9 次不同、16 次信号弱和 25 次后验未定。沿用 PP.H4 > 0.8 的通过门槛、原 PP.H3 > 0.8 的不同变异标记。弱信号以 PP.H0–H2 合计 > 0.8 作展示标记。
- 归档 APOH 与 MST1 严格 r² < 0.001 的 12 项估计。FinnGen HF 严格版一致性仅 APOH 的 UKB-PPP assay 达到。APOH 完整 cis 双平台领头 rs1801689 A>C 为同靶错义。MST1 完整 cis 领头 rs2172252、rs11130213 无同靶错义。
- 位点统计提取前登记 Pan-UK Biobank EUR 三项 IRNT 生化指标、rs1801689 ±500 kb 窗口和原共定位判据。九次两两共定位 PP.H4 均超过 0.997。来源、查询坐标、样本量及 SHA-256 归档于 `work/c2/final_lipid/`。血脂为最终位点补充，原主要结局和 BH 家族维持锁定。
- 按原证据阶梯存档 A、B、C、D 四档，分别为 1、1、9、5 个。按用户本轮指令冻结，名单、主要结局和判据封存，停止新增分析。 [最终报告](stage2_final_report.md) · [冻结记录](analysis_freeze.md)
