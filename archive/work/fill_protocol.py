from pathlib import Path
import pymupdf as pdf

original = Path("protocol/locked_protocol_original.pdf")
filled = Path("outputs/protocol_stage_A_completed.pdf")
doc = pdf.open(original)
blue = (0.09,0.24,0.42)

def mask(page, words):
    for item in words:
        assert item[4] in {"____", "/"}
        rect = pdf.Rect(item[:4])
        page.add_redact_annot(rect,fill=(1,1,1),cross_out=False)
    page.apply_redactions(images=0,graphics=0,text=0)

def write(page,x,y,val, size=9.5, limit=523):
    latin = val.isascii()
    fontname = "helv" if latin else "china-s"
    font = pdf.Font(fontname=fontname)
    assert x+font.text_length(val,fontsize=size) < limit,(x,y,val,size,limit)
    page.insert_text((x,y),val,fontsize=size,fontname=fontname,color=blue)

p = doc[0]
words = [w for w in p.get_text("words") if w[1]>380 and (w[4]=="____" or w[4]=="/" and 271<w[0]<280)]
assert len(words)==7, words
mask(p,words)
write(p,248.51,391.8,"HPA v26.0 / 2026-12-02")
write(p,248.51,417.3,"Ferkingstad 2021, SomaScan v4, ST01/ST02 + 2 assays",9)
write(p,248.51,443.5,"Sun 2023, Olink Explore 3072, EUR discovery ST3/ST9",8.8)
write(p,248.51,469.7,"GTEx v8 Liver, eGenes + significant variant-gene pairs",9)
write(p,402.8,495.9,"NYGC 30x 2022-04-22 (503)",7.9)

p = doc[1]
words = [w for w in p.get_text("words") if w[4]=="____" and w[1]<300]
assert len(words)==23, len(words)
mask(p,words)
rows=[
    (130.5,"GCST90244711 (Khurshid 2023)",180.5,"43,230","多祖源","是"),
    (156.7,"HERMES2_GWAS_HF_EUR (Henry 2025)",180.5,"1,708,342","欧洲",""),
    (182.9,"R12",347.9,"500,348","",""),
    (209.1,"GCST90435261 (Tadros 2025)*",180.5,"36,083","欧/未详","是"),
    (235.3,"GCST90435266 (Tadros 2025)*",180.5,"35,052","欧/未详","是"),
    (260.8,"I9_HYPTENSHD (R12)",275.47,"357,362","",""),
    (287.0,"GCST90029073 (Haas 2021)",180.5,"32,974","欧洲","是"),
]
for y,name,sx,n,anc,ukb in rows:
    write(p,sx,y,name,9.0,limit=376)
    write(p,386.18,y,n,8.3,limit=429)
    if anc:
        write(p,435.69,y,anc,8.3,limit=467)
    if ukb:
        write(p,473.94,y,ukb,8.6)
write(p,47,310.0,"* LVEF/GLS 填公开登记版本，本地文件对应关系待核。阶段 A 未打开结局 GWAS 文件。",8.0)
doc.save(filled,garbage=4,deflate=True)
print(filled)
