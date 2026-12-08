# 外部观察性队列复核（事后分析）｜最终报告

**S9 完整公开两个队列共有的 4,404 个探针结果。** 工作表含 4,404 个唯一 SeqId，每条均有 beta、SE 和 P。128 条达到作者的 Bonferroni 阈值（0.05/4,404），4,276 条未达到，其中 3,495 条的 P ≥ 0.05。S8 的 CHS 和 AGES-RS 两列各有同一组 4,404 个探针，分别按 SeqId 查找。Njoroge 的 ARIC S15 未纳入。 [Njoroge 正文](https://doi.org/10.1161/CIRCGEN.124.005031) · [官方工作簿](https://pmc.ncbi.nlm.nih.gov/articles/instance/12912791/bin/NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx)

固定 Figure 3B 的 25 个蛋白，原分类为 23 个 A（含 1 个 A′）及 2 个 B。匹配 **21/25**，达到了锁定的 20 个探针覆盖门槛。所有具有同一 SeqId 且完成靶点核对的探针均纳入，外部 P 值未参与选择。 [锁定规则](../protocol/external_cohort_rules.md) · [锁定校验值](../protocol/external_cohort_rules.sha256) · [冻结比较表](figure_source/supp/FigS4_fixed_figure3b.csv)

## S9 主要结果

| 指标 | 匹配分母 m = 21 | 固定分母 N = 25 |
|---|---:|---:|
| 精确匹配且有可估计的 S9 效应 | 21/21 | 21/25 |
| 与 Shah 的 HR 方向一致 | 21/21 | 21/25 |
| 方向一致且外部 95% CI 排除 1 | 20/21 | 20/25 |
| 外部 A，含 A′ | 18/21 | 18/25 |
| 其中 A′ | 1/21 | 1/25 |
| 严格 A | 8/21 | 8/25 |
| 方向一致且为 A（含 A′） | 18/21 | 18/25 |
| 方向一致且为严格 A | 8/21 | 8/25 |
| B | 3/21 | 3/25 |
| C，含 C+ | 0/21 | 0/25 |
| 其中 C+ | 0/21 | 0/25 |
| 方向相反 | 0/21 | 0/25 |
| 方向未定（HR 恰等于 1） | 0/21 | 0/25 |

- **FCN2** 是唯一在 S9 与 Shah 同方向、但外部 CI 含 1 的探针。归为 A，但不满足严格 A。
- **APOA2** 为唯一 A′，并达到严格 A。外部 B 为 ASGR1、EPO 和 IGFBP1。EPO 从原 A 变为 B，是匹配蛋白中唯一改变主要分类的蛋白。
- 严格 A 的 8 个蛋白为 AFM、APOA2、C9、FGL1、KLKB1、SERPINA1、SERPINA3 和 SERPINA4。
- 四个未匹配探针在 S9 和 S8 中的缺失一致。BCHE 的冻结 15514-26 缺失，表内有同基因 8239-223；CCL15 的 18289-16 缺失，表内有 3509-1、14109-15；SAA1 的 15515-2 缺失，表内有 4336-2；SAA2 的 18832-65 和对应基因名均缺失。同基因的其他探针未用于替换。

同一批 21 个蛋白中，外部 HR 有 20 个比原始 HR 更接近 1（例外为 PROC）。原始与外部的主要 A 分别为 19/21 和 18/21，严格 A 分别为 17/21 和 8/21。

## S8 分队列一致性

| 队列 | 匹配 | 与 Shah 同方向 | 同方向且 95% CI 排除 1 | 方向相反 |
|---|---:|---:|---:|---:|
| CHS | 21/25 | 21/21（21/25） | 17/21（17/25） | 0/21 |
| AGES-RS | 21/25 | 21/21（21/25） | 13/21（13/25） | 0/21 |

S8 的方向和区间可从原工作簿按 S27 的经核对行号在本地复现。SERPINA3 的锁定 SeqId 4153-11 在 S9 和 CHS 标为 SERPINA3，在 AGES-RS 标为 SERPINA3;KLK3。该标注与 HPA 记录的同一探针也结合 KLK3 一致。保留同探针的比较，并明确该结果是探针层面的观察性证据。 [Human Protein Atlas · SERPINA3](https://www.proteinatlas.org/ENSG00000196136-SERPINA3/blood)

## 数据口径与可追溯性

- **队列重叠。** CHS 是 HERMES2 欧洲全因 HF 荟萃的贡献队列（1,123 例和 2,145 名对照），个体交集未知。AGES-RS 未在 HERMES2 补充表 1、21、22 中单列，HERMES2 包含冰岛 deCODE，因此无法排除间接重叠。 [Henry 队列表](https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-024-02064-3/MediaObjects/41588_2024_2064_MOESM6_ESM.xlsx)
- **效应尺度。** 两项观察性研究均对 SomaScan RFU 作 log₂ 转换和标准化，Cox HR 按各自队列每 1 SD 蛋白丰度报告。S8/S9 发布 Cox beta 和 SE，按 exp(beta) 及 exp(beta ± 1.95996398454 × SE) 得到 HR 和 95% CI。S9 的 beta 和 SE 最多公开四位小数，未获得更高精度的 pooled beta 或 SE。先用源单元格的全部精度分类，再对表面值取三位小数，原 Shah HR 和 HERMES2 RR 沿用冻结值。没有判定恰好落在规则边界上。HR 与遗传 RR 的量级比较为描述性。 [Njoroge 补充方法](https://discovery.ucl.ac.uk/id/eprint/10221244/48/Lumbers_CGPM%20Supplemental%20Materials%20Combined%20Clean-%20Proteomic%20Profiling%20of%20Incident%20Heart%20Failure_Njoroge-T4_Final.pdf) · [Shah 方法](https://www.nature.com/articles/s41467-023-44680-3#Sec7)
- **检测平台。** 21 个 Shah–Njoroge 匹配均基于同一观察性 SomaScan SeqId。对其中 20 个，冻结遗传暴露来自同 SeqId 的 deCODE SomaScan。APOA2 的遗传暴露来自 UKB-PPP Olink（OID30686），按单靶 UniProt P02652 与观察性 SomaScan 探针 7127-3 对应。平台与探针号逐行保留。
- **审计。** S27 的三个模型行号与工作簿逐项核对。独立 R 核算复核了输出中的 HR、95% CI、判定类别与严格边界。作者提供的 Njoroge 工作簿 SHA-256 为 `338ba23015a020c38a577a094a7270d9954e8448715c75a5b77eb59e255ee4db`。冻结比较表 SHA-256 为 `bdca56c6628796de573eab27dcd54060b06e128bece02fa7ae726fcf97bba0db`。 [偏离日志](../protocol/deviation_log.md)

[Table S27 来源行号](Table_S27.csv) · [本地复现](../README.md#reproduce-the-post-hoc-external-observational-check) · [肾功能覆盖预检](../archive/external_observational_prechecks/precheck_A_renal_adjustment.md) · [已归档的检测一致性预检](../archive/external_observational_prechecks/precheck_B_orthogonal_assays.md)
