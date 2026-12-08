from pathlib import Path

import pymupdf as pdf

root = Path("outputs")
original = root / "肝源性分泌蛋白_MR执行清单_阶段A填表版.pdf"
target = root / "protocol_amendment_P.pdf"
doc = pdf.open(original)
navy = (0.079, 0.20, 0.34)
ink = (0.14, 0.17, 0.20)
muted = (0.33, 0.39, 0.45)
line = (0.83, 0.87, 0.90)
cjk = pdf.Font(fontfile="work/patchP_hiragino.otf")

def label(page, x, y, value, size=9, color=ink):
    page.insert_font(fontname="patchsc",fontbuffer=cjk.buffer)
    page.insert_text((x,y), value, fontsize=size, fontname="patchsc", color=color)

def wrap(s, width, size):
    out = []
    for paragraph in s.split("\n"):
        current = ""
        for ch in paragraph:
            if current and cjk.text_length(current + ch, fontsize=size) > width:
                out.append(current)
                current = ch
            else:
                current += ch
        out.append(current)
    return out

p = doc[1]
for s in ("GCST90244711 (Khurshid 2023)", "43,230", "多祖源"):
    found = p.search_for(s)
    assert len(found) == 1, (s,found)
    p.add_redact_annot(found[0], fill=(1,1,1), cross_out=False)
p.apply_redactions(images=0, graphics=0, text=0)
label(p,180.5,130.5,"GCST90797578 (Nicholls 2026, P4)",9,navy)
label(p,386.18,130.5,"56,204",8.3,navy)
label(p,435.69,130.5,"欧洲",8.3,navy)
label(p,370,60.2,"P1 核对见第 0 节续表",9.2,navy)

# The inserted sheet has its own numbering. The four original pages retain their labels.
p=doc.new_page(pno=2,width=595.92,height=842.88)
left=44
right=552
label(p,left,60,"第 0 节结局核对表",21,navy)
label(p,left,81,"补丁 P1 / P4   |   2026-12-02",10,muted)
label(p,left,104,"结局登记及队列元数据核对。B1 待启。",10.0,ink)
widths=[96,113,57,85,48,109]
assert sum(widths)==right-left
head=["GWAS","来源队列","族裔","欧洲单独汇总","UKB 影像","与 Haas 肝脂肪重叠"]
data=[
 ("LV mass（P4 主）\nGCST90797578","Nicholls 2026\nUKB CMR 未指数化\n56,204 人","欧洲","是，本登记即欧裔单性状","是","同一影像项目\n交集未知，无法排除"),
 ("LV mass（原登记）\nGCST90244711","Khurshid 2023\nUKB CMR 未指数化\n43,230 人","多祖源","未见该表型独立欧版。已发表欧裔分析为 LVMI","是","同一影像项目\n交集未知，无法排除"),
 ("肝脂肪\nGCST90029073","Haas 2021\nUKB 腹部 MRI\n32,974 人","欧洲","是，本登记即欧洲祖裔","是","作为重叠核对参照"),
 ("LVEF\nGCST90435261","Tadros 2025\nUKB CMR，36,083 人","欧洲或未报告","未见独立纯欧版","是","同一影像项目\n交集未知，无法排除"),
 ("GLS\nGCST90435266","Tadros 2025\nUKB CMR，35,052 人","欧洲或未报告","未见独立纯欧版","是","同一影像项目\n交集未知，无法排除"),
 ("全因 HF\nHERMES2 EUR","Henry 2025\n含 UKB、deCODE、\nFinnGen R3 等","欧洲","是，139,533 病例及 1,568,809 对照","UKB 一般\n队列","经 UKB 可部分重叠\n个体交集未知"),
 ("HF 敏感性\nI9_HEARTFAIL R12","FinnGen\n37,653 病例\n462,695 对照","芬兰","芬兰单队列","否","按来源队列无"),
 ("高血压性心脏病\nI9_HYPTENSHD\nR12","FinnGen\n11,728 病例\n345,634 对照","芬兰","芬兰单队列","否","按来源队列无"),
 ("P2 备份暴露\nNAFLD R13","FinnGen\n3,943 病例\n496,243 对照","芬兰","芬兰单队列","否","按来源队列无"),
]
y=122
for i, values in enumerate([head]+data):
    size=8.3
    nrows=[wrap(v,w-12,size) for v,w in zip(values,widths)]
    h=max(27,12+11.1*max(map(len,nrows)))
    shade=(0.90,0.94,0.98) if i==0 else (0.974,0.981,0.987) if i%2 else (1,1,1)
    x=left
    for w, rows in zip(widths,nrows):
        p.draw_rect(pdf.Rect(x,y,x+w,y+h),color=line,fill=shade,width=0.5)
        for n,s in enumerate(rows):
            label(p,x+6,y+13+n*11.1,s,size,navy if i==0 else ink)
        x+=w
    y+=h
y+=24
assert y<720
label(p,left,y,"本地版本核验",12,navy)
for block in [
    "LVEF：已核公开登记，未定位到可归属该编号的已有本地文件。",
    "GLS：找到本地 GLS.tsv，缺少可确认编号的来源记录。",
    "P2：按无法排除 UKB 影像重叠处理。Haas 标为探索性，两套门槛均通过才保留肝脂肪轴。",
    "详细证据和逐对样本重叠分别见 outcome_audit.md 与 sample_overlap.md。",
]:
    for s in wrap(block,right-left,9.0):
        y+=16
        label(p,left,y,s,9.0,ink)
assert y<785
p.draw_line((left,798),(right,798),color=line,width=0.6)
label(p,right-75,817,"第 0 节续表",8,muted)
doc.save(target,deflate=True,garbage=4)
print(target)
