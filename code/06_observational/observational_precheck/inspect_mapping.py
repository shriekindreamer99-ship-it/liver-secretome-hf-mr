from openpyxl import load_workbook
from collections import Counter
from pathlib import Path
import csv
base=Path('private_inputs/exposure_sources')
root=Path('work/observational_precheck')
leads={r['gene']:(r['platform'],r['assay']) for r in csv.DictReader(open('outputs/c1_stage1_leads.csv'))}
dec=load_workbook(base/'decode2.xlsx',read_only=True,data_only=True)
rows=[r[:13] for r in dec['ST01'].iter_rows(min_row=4,values_only=True) if r[0]]
idx={str(r[0]):r for r in rows}
print('selected platforms',Counter(p for p,_ in leads.values()))
print('type distribution',Counter(r[8] for r in rows))
print('remarks',Counter(r[4] for r in rows).most_common(18))
print('deCODE status frozen',Counter((idx[a][8],idx[a][4]) for p,a in leads.values() if p=='deCODE'))
print('frozen annotated names with punctuation:')
for g,(p,a) in leads.items():
 if p=='deCODE':
  r=idx[a]
  if ',' in str(r[6]) or ';' in str(r[6]) or ';' in str(r[3]) or str(r[3])!=g or any(q in r[2].lower() for q in ['isoform','fragment','complex','subunit','chain','precursor']):
   print(g,*r[:9])
print('Olink complex:',[(g,a) for g,(p,a) in leads.items() if p=='UKB_PPP' and '_' in a])
w=load_workbook(root/'shah/41467_2023_44680_MOESM17_ESM.xlsx',read_only=True,data_only=True)
s=w['Figure 2a and 2b']; c=Counter(); allgenes={}
for r in s.iter_rows(min_row=4,values_only=True):
 if not str(r[2]).startswith('SeqId_'): continue
 seq=r[2][6:]
 c[(r[8],all(isinstance(x,(int,float)) for x in r[3:7]))]+=1
 if r[8]=='Visit 3':allgenes[seq]=r[11]
print(c)
print('shah no annotation in reference:',len(set(allgenes)-idx.keys()))
for a,g in list(allgenes.items()):
 if g and (a not in idx or (g in leads and idx[a][3]!=g)):
  if g in leads: print('potential discrep.',a,g,idx.get(a,[] )[:8])
for name in ['Supplemental Figure 4']:
 q=w[name];print(name)
 for row in q.iter_rows(min_row=2,max_row=5,values_only=True):
  print(row[:25])
