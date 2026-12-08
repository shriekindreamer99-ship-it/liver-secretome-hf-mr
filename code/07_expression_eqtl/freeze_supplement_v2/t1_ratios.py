"""Add GTEx v8 liver/heart TPM ratios to the frozen T1 labels."""
import csv
from pathlib import Path

OUT = Path('outputs')
source = OUT/'t1_tissue_expression_16.csv'
with source.open(newline='') as f:
    table = list(csv.DictReader(f))

rows = []
for r in table:
    liver, ventricle, atrium = map(float, (r['GTEx_liver_TPM'],r['GTEx_heart_left_ventricle_TPM'],
                                         r['GTEx_heart_atrial_appendage_TPM']))
    rows.append(dict(gene=r['gene'],ensembl_id=r['ensembl_id'],GTEx_v8_GENCODE=r['GTEx_v8_GENCODE'],
                     liver_TPM=liver,left_ventricle_TPM=ventricle,atrial_appendage_TPM=atrium,
                     liver_to_left_ventricle_TPM_ratio=liver/ventricle if ventricle else '',
                     liver_to_atrial_appendage_TPM_ratio=liver/atrium if atrium else '',
                     left_ventricle_ratio_status='可计算' if ventricle else '分母为 0 TPM',
                     atrial_appendage_ratio_status='可计算' if atrium else '分母为 0 TPM',
                     interpretation=r['interpretation']))
assert len(rows)==16 and [r['interpretation'] for r in rows]==[r['interpretation'] for r in table]
with (OUT/'t1_tissue_TPM_ratios.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,list(rows[0])); w.writeheader(); w.writerows(rows)

archive=Path('work/freeze_supplement_v2/deviation_log_before_t2.md')
rules=[s for s in archive.read_text().splitlines() if s.startswith('2. **T1 组织表达。**')]
assert len(rules)==1
(OUT/'t1_classification_rule_original.md').write_text('# T1 判读规则原文\n\n'+rules[0]+'\n')

def fmt(value):
    return f'{value:,.4g}' if value!='' else '—（分母 0）'

lines=['# T1 组织 TPM 与肝／心表达比', '',
       '使用 GTEx v8 组织中位 TPM。各比值为肝 TPM 除以同一基因对应心脏部位的 TPM。分母为零时留空。比值为组织描述指标，分档直接沿用已存档的原规则与原结果。 [规则原文](t1_classification_rule_original.md) · [原分档与细胞表达](t1_tissue_expression_16.md)', '',
       '| 基因 | 肝 TPM | 左心室 TPM | 心耳 TPM | 肝／左心室 | 肝／心耳 | 原分档标签 |',
       '|---|---:|---:|---:|---:|---:|---|']
keys=('liver_TPM','left_ventricle_TPM','atrial_appendage_TPM','liver_to_left_ventricle_TPM_ratio','liver_to_atrial_appendage_TPM_ratio')
for r in rows:
    lines.append('| '+' | '.join([r['gene'],*(fmt(r[k]) for k in keys),r['interpretation']])+' |')
(OUT/'t1_tissue_TPM_ratios.md').write_text('\n'.join(lines)+'\n')
