"""Draw the seven vector panels from the release TSVs. python figure2.py INPUT_DIR OUTPUT.pdf"""

import argparse,csv

from pathlib import Path

from math import log10

from itertools import groupby

from reportlab.pdfgen.canvas import Canvas

from reportlab.lib.colors import HexColor

from reportlab.pdfbase import pdfmetrics

from reportlab.pdfbase.ttfonts import TTFont



W,H=720,489

PRINT_WIDTH=463.45

INK='#202928';MUTED='#5a6662';AX='#89918e';GRID='#e2e6e4';PRES='#347875';ABS='#b2785d'

def read(d,n):

    with (d/(n+'.tsv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))

def mix(a,b,v):

    a=a.lstrip('#');b=b.lstrip('#');return '#'+''.join(f'{round(int(a[i:i+2],16)*(1-v)+int(b[i:i+2],16)*v):02x}' for i in (0,2,4))

def text(c,x,y,s,size=10,font='regular',align='left',color=INK):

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



def line(c,x,y,xx,yy,color=AX,lw=.7):

    c.setStrokeColor(HexColor(color));c.setLineWidth(lw);c.line(x,y,xx,yy)

def rect(c,x,y,w,h,color):

    c.setFillColor(HexColor(color));c.rect(x,y,w,h,fill=1,stroke=0)

def face(c,points,color):

    p=c.beginPath();p.moveTo(*points[0])

    for point in points[1:]:p.lineTo(*point)

    p.close();c.setFillColor(HexColor(color));c.setStrokeColor(HexColor('#a4aaa5'));c.setLineWidth(.4);c.drawPath(p,stroke=1,fill=1)

def title(c,x,y,letter,s):

    text(c,x,y,'('+letter.lower()+')',15,'bold');text(c,x+23,y+1,s,12,'cn')

def shade(v):

    return mix('#f5f4ef',PRES if v<0 else '#ad6952',min(1,abs(v)/3))

def training(c,x,tag,label,examples,info):

    title(c,x,474,tag,label)

    n=int(info['n_train' if tag=='A' else 'n_test'])

    text(c,x+86,475,f'n = {n:,}',10,'regular','left',MUTED)

    cell=11.7; floor=385; rowh=12.8

    samples=[r for r in examples if r['split']==('train' if tag=='A' else 'test')]

    for k,origin,cap,col,nfeat in [('dietary',x+6,'膳食特征','#608b5c',int(info['n_diet'])),('microbial',x+76,'微生物特征','#596764',int(info['n_micro']))]:

        c.setLineWidth(.55);c.setStrokeColor(HexColor('#a3ada4'))

        c.roundRect(origin-2,443,4*cell+5,14,2.5,stroke=1,fill=0)

        text(c,origin+2*cell,446.5,cap,9.5,'cn','center')

        edge=origin+4*cell;top=floor+4*rowh

        face(c,[(origin,top),(origin+2.8,top+2.8),(edge+2.8,top+2.8),(edge,top)],mix('#ffffff',col,.09))

        face(c,[(edge,floor),(edge+2.8,floor+2.8),(edge+2.8,top+2.8),(edge,top)],mix('#ffffff',col,.22))

        for r in samples:

            if r['kind']!=k:continue

            i,j=int(r['row'])-1,int(r['column'])-1

            rect(c,origin+j*cell,floor+(3-i)*rowh,cell-.6,rowh-.65,mix('#f1f3ee',col,float(r['training_percentile'])))

        for j in (0,4):line(c,origin+j*cell,floor,origin+j*cell,floor+4*rowh,'#a0aaa4',.5)

        for ht in (0,4):line(c,origin,floor+ht*rowh,origin+4*cell,floor+ht*rowh,'#a0aaa4',.5)

        text(c,origin+2*cell,370,f'{nfeat:,}',9.8,'regular','center',MUTED)

    text(c,x+64,406,'+',13,'regular','center',AX)

    line(c,x+128,410,x+141,410,MUTED,1)

    line(c,x+137,413,x+141,410,MUTED,1);line(c,x+137,407,x+141,410,MUTED,1)

    text(c,x+154,447,'结局',9.9,'cn','center')

    for i in range(4):

        y=floor+(3-i)*rowh;v=int(next(r['outcome'] for r in samples if int(r['row'])==i+1))

        rect(c,x+147,y,14,rowh-.65,'#d6a88c' if v else '#edf0ec')

        text(c,x+154,y+2.4,v,9,'regular','center')

    text(c,x+154,370,'y',10,'italic','center')

def importance(c,micro):

    title(c,362,474,'C','特征重要性')

    x0,x1,y0,y1=387,564,383,456

    ux=lambda v:x0+(v-.5)*(x1-x0)/20;uy=lambda v:y0+(y1-y0)*v/1.8

    line(c,x0,y0,x0,y1);line(c,x0,y0,x1,y0)

    for t in [0,.5,1,1.5]:

        line(c,x0-2,y0 if t==0 else uy(t),x0,uy(t));text(c,x0-4,uy(t)-3,f'{t:g}',8.4,'regular','right')

    for r in micro:

        j=int(r['rank']);v=float(r['mean_abs_SHAP'])*1000

        bar_width = 0.70 * (x1 - x0) / 20

        rect(c,ux(j)-bar_width/2, y0,bar_width,uy(v)-y0,'#a36d55' if j==17 else '#798680')

    for j in [1,10,17,20]:

        text(c,ux(j),373,j,8.3,'regular','center','#935a44' if j==17 else INK)

    text(c,(x0+x1)/2,361,'微生物特征排名',9.6,'cn','center')

    # Draw ×10⁻³ with a raised exponent, using ordinary numerals.
    c.saveState()
    multiplier=c.beginText(x0+1,y1+2)
    size=7*W/PRINT_WIDTH
    multiplier.setFillColor(HexColor('#000000'))
    multiplier.setFont('regular',size);multiplier.textOut('×10')
    multiplier.setFont('regular',size*.72);multiplier.setRise(size*.40)
    multiplier.textOut('−3');multiplier.setRise(0)
    c.drawText(multiplier);c.restoreState()
    c.saveState();c.translate(364,(y0+y1)/2);c.rotate(90);text(c,0,0,'重要性',8.3,'cn','center');c.restoreState()

def roc(c,val,info):

    title(c,597,474,'D','测试集 ROC 曲线')

    x0,x1,y0,y1=627,700,383,456

    X=lambda frac:x0+(x1-x0)*frac;Y=lambda frac:y0+(y1-y0)*frac

    line(c,x0,y0,x1,y0);line(c,x0,y0,x0,y1)

    c.saveState();c.setDash(3,2);line(c,x0,y0,x1,y1,'#bdc3be',.8);c.restoreState()

    pos=sum(int(r['observed']) for r in val);neg=len(val)-pos;fp=tp=0

    curve=c.beginPath();curve.moveTo(x0,y0)

    for _,records in groupby(sorted(val,key=lambda z:-float(z['predicted'])),lambda u:float(u['predicted'])):

        q=[int(r['observed']) for r in records];tp+=sum(q);fp+=len(q)-sum(q)

        curve.lineTo(X(fp/neg),Y(tp/pos))

    c.setLineWidth(1.25);c.setStrokeColor(HexColor(INK));c.drawPath(curve)

    for t in [0,.5,1]:

        text(c,X(t),372,f'{1-t:.1f}',8.4,'regular','center');text(c,x0-4,Y(t)-3,f'{t:g}',8.4,'regular','right')

    text(c,(x0+x1)/2,361,'特异度',9,'cn','center')

    c.saveState();c.translate(x0-26,(y0+y1)/2);c.rotate(90);text(c,0,0,'灵敏度',9,'cn','center');c.restoreState()

    text(c,x1-2,y0+17,'AUROC',8.4,'regular','right')

    text(c,x1-2,y0+4,format(float(info['auroc']),'.3f'),8.4,'regular','right')

def boxes(c,rows,kind,x):

    is_micro=kind=='microbial'; part=[r for r in rows if r['kind']==kind]

    title(c,x,335,'E' if is_micro else 'F','微生物特征' if is_micro else '膳食特征')

    l=x+192;r=x+310;fc=x+335

    text(c,x+3,312,'排名',8.8,'cn',color=MUTED);text(c,fc,312,'gFC',9,'regular','center')

    ticks=[0,4,8,12,16] if is_micro else [0,2,4,6]

    limit=16.7 if is_micro else 6.2

    xp=lambda v:l+(r-l)*v/limit

    for t in ticks:line(c,xp(t),164,xp(t),306,GRID,.48)

    for i,row in enumerate(part):

        yy=299-i*24-(5 if is_micro and i==5 else 0)

        text(c,x+10,yy-3,row['rank'],9.6,'regular','center',MUTED)

        label=row['label']

        if is_micro:

            prefix, taxon = label.split('__', 1)

            prefix += '__'

            label_x = x + 24

            text(c,label_x,yy-3.2,prefix,9.4)

            offset = pdfmetrics.stringWidth(prefix,'regular',7*W/PRINT_WIDTH)

            assert label_x+offset+pdfmetrics.stringWidth(taxon,'italic',7*W/PRINT_WIDTH)<l-2

            text(c,label_x+offset,yy-3.2,taxon,9.4,'italic')

        else:

            labels={'Sorbitol_in_g':'山梨醇', 'Soluble_Dietary_Fiber_in_g':'可溶性膳食纤维',

                    'Pineapple__fresh_and_canned':'菠萝',

                    'Refined_Grains__ounce_equivalents__in_oz_eq':'精制谷物','Glutamic_Acid_in_g':'谷氨酸'}

            text(c,x+21,yy-3.2,labels[label],9.4,'cn')

        for prefix,dy,col in [('absence',-3.25,ABS),('presence',3.25,PRES)]:

            low,q1,q2,q3,hi=[xp(float(row[prefix+'_'+t])) for t in ('low','q1','median','q3','high')]

            assert l-1e-6<=low<=hi<=r

            cy=yy+dy

            line(c,low,cy,hi,cy,col,.95)

            for xx in [low,hi]:line(c,xx,cy-2,xx,cy+2,col,.8)

            if hi-low<.0001:rect(c,q2-1.85,cy-1.85,3.7,3.7,col)

            else:

                rect(c,q1,cy-2.3,max(.6,q3-q1),4.6,col);line(c,q2,cy-2.4,q2,cy+2.4,INK,.85)

        v=float(row['gFC']);rect(c,fc-13.5,yy-7.3,27,14.6,shade(v))

        text(c,fc,yy-3.2,f'{v:.2f}',9.2,'regular','center')

    line(c,l,163,r,163)

    for t in ticks:

        line(c,xp(t),163,xp(t),160);text(c,xp(t),150,t,9,'regular','center')

    text(c,(l+r)/2,136,'log2(CPM + 1)' if is_micro else 'log2(摄入量 + 1)',9.6,'cn','center')

def scatter(c,d):

    title(c,4,108,'G','两菌相对丰度')

    vals=read(d,'agp_joint_abundance')

    r, = read(d,'agp_correlations')

    x0,x1,y0,y1=304,598,29,125

    xp=lambda v:x0+(x1-x0)*(log10(v)-log10(.00085))/(log10(2.15)-log10(.00085))

    yp=lambda v:y0+(y1-y0)*(log10(v)-log10(.00017))/(2-log10(.00017))

    line(c,x0,y0,x1,y0);line(c,x0,y0,x0,y1)

    for v in (.001,.01,.1,1):

        px=xp(v);line(c,px,y0,px,y0-3);text(c,px,16,f'{v:g}',9,'regular','center')

    for v in (.001,.1,10):

        py=yp(v);line(c,x0,py,x0-3,py);text(c,x0-5,py-3,f'{v:g}',9,'regular','right')

    text(c,(x0+x1)/2,3,'肠道氨基酸球菌（%）',10,'cn','center')

    c.saveState();c.translate(x0-43,(y0+y1)/2);c.rotate(90);text(c,0,0,'瘤胃乳杆菌（%）',10,'cn','center');c.restoreState()

    text(c,x1-6,111,f"n = {len(vals)}     ρ = {float(r['rho']):.2f}",10,'regular','right')

    for v in vals:

        c.setLineWidth(.85);c.setStrokeColor(HexColor(INK));c.setFillColor(HexColor('#ffffff'))

        c.circle(xp(float(v['candidate_pct'])),yp(float(v['target_pct'])),2.05,stroke=1,fill=1)

def draw(d,out,fonts):

    for tag,file in [('regular','arial.ttf'),('bold','arialbd.ttf'),('italic','ariali.ttf'),('cn','SIMYOU.TTF')]:

        pdfmetrics.registerFont(TTFont(tag,str(fonts/file)))

    c=Canvas(str(out),pagesize=(PRINT_WIDTH,H*PRINT_WIDTH/W),invariant=1)

    c.scale(PRINT_WIDTH/W, PRINT_WIDTH/W)

    c.setTitle('联合乳杆菌属的菌群与膳食预测特征及候选菌对的丰度关系')

    info=read(d,'fig2_model')[0];cells=read(d,'fig2AB_examples')

    for x,t,label in [(4,'A','训练集'),(180,'B','测试集')]:training(c,x,t,label,cells,info)

    ranks=sorted([r for r in read(d,'top20_microbes') if r['target']==info['target']],key=lambda q:int(q['rank']))

    assert len(ranks)==20

    importance(c,ranks);roc(c,read(d,'fig2D_predictions'),info)

    tab=read(d,'fig2EF_features');boxes(c,tab,'microbial',4);boxes(c,tab,'dietary',367)

    for xx,label,col in [(50,'目标属不存在',ABS),(150,'目标属存在',PRES)]:

        rect(c,xx,134,10,5,col);text(c,xx+14,132,label,9.6)

    # The colour scale uses a common zero for both groups of features.

    text(c,391,175,'gFC',9.2)

    for j in range(32):rect(c,415+j*2,175,2.1,5,shade(-3+6*j/31))

    for xx,label in [(415,'−3'),(447,'0'),(479,'+3')]:text(c,xx,165,label,8.1,'regular','center')

    scatter(c,d);c.showPage();c.save()

if __name__=='__main__':

    cli=argparse.ArgumentParser();cli.add_argument('data',type=Path);cli.add_argument('pdf',type=Path);cli.add_argument('--font-dir',type=Path,default=Path('C:/Windows/Fonts'))

    args=cli.parse_args();draw(args.data,args.pdf,args.font_dir)

