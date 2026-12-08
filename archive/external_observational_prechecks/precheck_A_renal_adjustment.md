# 预检 A · 肾功能调整结果可得性

**NO-GO 用于固定 25 个蛋白的整体肾功能敏感性比较。** S18、S21 各发布 128 个唯一 SeqId，名单均与 S9 中达到作者 Bonferroni 阈值（0.05/4,404）的 128 个探针完全一致。两表各精确覆盖固定 25 个探针中的 **7/25（28%）**，对应同一组蛋白。 [Njoroge 官方补充工作簿](https://pmc.ncbi.nlm.nih.gov/articles/instance/12912791/bin/NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx) · [统计方法](https://discovery.ucl.ac.uk/id/eprint/10221244/48/Lumbers_CGPM%20Supplemental%20Materials%20Combined%20Clean-%20Proteomic%20Profiling%20of%20Incident%20Heart%20Failure_Njoroge-T4_Final.pdf)

| 表 | 模型 | 发布范围 | 固定 SeqId 覆盖 | 效应单位 |
|---|---|---|---:|---|
| S18 | 仅 CHS，将基于肌酐的 eGFR 替换为基于肌酐和胱抑素 C 的 eGFR | S9 的 128 个 Bonferroni 阳性探针 | 7/25 | 与 S8 一致，beta 为蛋白每 1 SD 的 Cox log HR |
| S21 | CHS 与 AGES-RS 荟萃，以分类肌酐 eGFR 替换连续肌酐 eGFR | 同一组 128 个 Bonferroni 阳性探针 | 7/25 | 与 S9 一致，beta 为蛋白每 1 SD 的荟萃 log HR |

覆盖的探针为 AFM（4763-31）、APOF（12370-30）、C9（3060-43）、KLKB1（4152-58）、PLG（3710-49）、PROC（2961-1）和 SERPINA4（3449-58）。固定集合剩余 18 个探针中，14 个在完整 S9 中有记录但未入选肾功能表，另 4 个未在 S9 按相同 SeqId 匹配到。两表只核对发布范围、探针身份和单位，未比较效应或计算衰减。 [逐探针覆盖与源行](precheck_A_SeqId_coverage.csv)
