"""Recreate Figure 1: python figure1.py DATA_DIR OUTPUT_DIR [FONT_DIR].
Inputs: genus_model_scores.tsv and agp_pair.tsv.
Fonts: YouYuan (SIMYOU.TTF), Arial regular, bold and italic. PDF output uses embedded subsets.
"""
from pathlib import Path
from math import acos, sqrt, pi, log10
from io import BytesIO, StringIO
import argparse, csv
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont


INK = '#242a2c'
RUST = '#914d38'
GREY = '#9ba7aa'
AXIS = '#6e7779'
W = 579.6
PRINT_WIDTH=463.45

def read(folder, name):
    text = (folder/(name+'.tsv')).read_text(encoding='utf-8-sig')
    return list(csv.DictReader(StringIO(text),delimiter='\t'))

def label(c,x,y,s,size=10,font='cn',align='left',color=INK):
    s=str(s)
    import re
    western='reg' if 'reg' in pdfmetrics.getRegisteredFontNames() else 'regular'
    size=7*W/PRINT_WIDTH
    runs=[]
    for fragment in re.findall(r'[\x00-\x7f]+|[^\x00-\x7f]+',s):
        face=western if fragment.isascii() and font=='cn' else font
        if not fragment.isascii() and any('\u2e80'<=v<='\uffef' for v in fragment): face='cn'
        runs.append((fragment,face,pdfmetrics.stringWidth(fragment,face,size)))
    length=sum(r[2] for r in runs)
    start=x-({'left':0,'right':1,'center':.5}[align])*length
    c.setFillColor(HexColor('#000000'))
    for fragment,face,advance in runs:
        c.setFont(face,size);c.drawString(start,y,fragment);start+=advance

def line(c,x,y,x1,y1,color=AXIS,width=.6):
    c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.line(x,y,x1,y1)

def title(c,x,y,letter,name):
    label(c,x,y,'('+letter.lower()+')',13,'bold')
    label(c,x+21,y,name,11.4)

def patch(c,x,y,dx,dy,color):
    c.setFillColor(HexColor(color));c.rect(x,y,dx,dy,stroke=0,fill=1)

def joint_area(r,R,d):
    return (r*r*acos((d*d+r*r-R*R)/(2*d*r))+
            R*R*acos((d*d+R*R-r*r)/(2*d*R))-
            .5*sqrt((-d+r+R)*(d+r-R)*(d-r+R)*(d+r+R)))

def figure_one(data, out, counts):
    H=192
    c=Canvas(str(out/'Figure_1.pdf'),pagesize=(PRINT_WIDTH,H*PRINT_WIDTH/W))
    c.scale(PRINT_WIDTH/W, PRINT_WIDTH/W)
    c.setTitle('Six genus classifiers and participant-level overlap')
    title(c,6,175,'A','6个乳酸菌属的预测表现')
    title(c,300,175,'B','两种菌在人群中的共同分布')
    genera={'Ligilactobacillus':'联合乳杆菌属','Limosilactobacillus':'黏液乳杆菌属','Leuconostoc':'明串珠菌属',
            'Lactobacillus':'乳杆菌属','Lacticaseibacillus':'乳酪杆菌属','Streptococcus':'链球菌属'}
    rows=sorted(read(data,'genus_model_scores'),key=lambda q:float(q['auroc']),reverse=True)
    x0,xend,y,h=34,275,55,90
    def Y(v):return y+h*v
    line(c,x0,y,xend,y)
    line(c,x0,y,x0,Y(1))
    for value in (0,.5,1):
        line(c,x0-3,Y(value),x0,Y(value))
        label(c,x0-5,Y(value)-3,f'{value:g}',8.3,'reg','right')
    c.saveState();c.translate(10,y+h*.5);c.rotate(90)
    label(c,0,0,'测试集 AUROC',8.7,'cn','center');c.restoreState()
    for i,row in enumerate(rows):
        x=x0+(i+.5)*(xend-x0)/6
        val=float(row['auroc']); g=row['genus']
        patch(c,x-9.7,y,19.4,val*h,RUST if g=='Ligilactobacillus' else GREY)
        label(c,x,Y(val)+4,f'{val:.3f}',8.9,'reg','center')
        c.saveState();c.translate(x+3,y-6);c.rotate(29)
        label(c,0,0,genera[g],8.4,'cn','right');c.restoreState()
    c.saveState();c.setDash(3,2);line(c,x0,Y(.5),xend,Y(.5),'#747d7d',.65);c.restoreState()

    n,both,only_t,only_c,none=counts
    T,C=both+only_t,both+only_c
    r=35.2; R=r*sqrt(C/T)
    lo,hi=R-r,R+r
    for _ in range(80):
        mid=(lo+hi)/2
        if joint_area(r,R,mid)>pi*r*r*both/T:lo=mid
        else:hi=mid
    dist=(lo+hi)/2
    assert abs(joint_area(r,R,dist)/(pi*r*r)-both/T)<1e-11
    cx,cy=407,85
    bigx=cx+dist
    def circ(x,r,fill):
        c.setFillColor(HexColor(fill));c.circle(x,cy,r,stroke=0,fill=1)
    circ(cx,r,'#c3ccce');circ(bigx,R,'#e2b9a8')
    c.saveState();clip=c.beginPath();clip.circle(cx,cy,r);c.clipPath(clip,stroke=0,fill=0)
    circ(bigx,R,'#ba9183');c.restoreState()
    for x,rad,edge in ((cx,r,'#637378'),(bigx,R,'#9a6150')):
        c.setStrokeColor(HexColor(edge));c.setLineWidth(.85);c.circle(x,cy,rad,stroke=1,fill=0)
    jointx=(cx+r+bigx-R)/2
    label(c,jointx,cy-4,str(both),12,'bold','center','#ffffff')
    label(c,cx-25,151,'瘤胃乳杆菌',11,'cn','center')
    label(c,cx-25,138,f'n = {T}',9,'reg','center')
    label(c,bigx+62,151,'肠道氨基酸球菌',11,'cn','center')
    label(c,bigx+62,138,f'n = {C}',9,'reg','center')
    line(c,cx-24,134,cx-12,cy+r-1,'#879295',.6)
    right_x = .82 * R
    line(c,bigx+62,134,bigx+right_x,cy+sqrt(R*R-right_x*right_x),'#879295',.6)
    line(c,jointx,cy-8,jointx,21,'#766962',.6)
    line(c,jointx,21,cx-10,21,'#766962',.6)
    label(c,cx-13,18,f'{both}/{T} = {100*both/T:.1f}%',10,'bold','right')
    c.showPage();c.save()

if __name__=='__main__':
    import sys
    data,out=map(Path,sys.argv[1:3]);fonts=Path(sys.argv[3]) if len(sys.argv)>3 else Path('C:/Windows/Fonts')
    for family,name in [('cn','SIMYOU.TTF'),('reg','arial.ttf'),('bold','arialbd.ttf'),('ita','ariali.ttf')]:
        pdfmetrics.registerFont(TTFont(family,str(fonts/name)))
    row=next(r for r in read(data,'agp_pair') if r['model']=='base')
    cells=[int(row[k]) for k in ('both','target_only','candidate_only','neither')]
    figure_one(data,out,(sum(cells),*cells))
