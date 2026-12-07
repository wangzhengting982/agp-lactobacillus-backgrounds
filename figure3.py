"""Reproduce both Figure 3 panels directly from macaque_abundance.tsv."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
font_dir = Path(os.environ.get("AGP_FONT_DIR", "C:/Windows/Fonts"))
for filename in ("SIMYOU.TTF", "arial.ttf", "arialbd.ttf", "ariali.ttf"):
    path = font_dir / filename
    if path.is_file():
        font_manager.fontManager.addfont(str(path))
family={f.name for f in font_manager.fontManager.ttflist}
cn=next(f for f in ['YouYuan','Noto Sans CJK SC','SimSun'] if f in family)
plt.rcParams.update({'font.family':['Arial',cn],'font.size':7,'axes.linewidth':.55,'axes.spines.top':False,'axes.spines.right':False,'xtick.labelsize':7,'ytick.labelsize':7,'axes.unicode_minus':False,'pdf.fonttype':42})
m=pd.read_csv(root/'macaque_abundance.tsv',sep='\t')
sp=['Ligilactobacillus ruminis','Acidaminococcus intestini']
animals=['O1','O2','Y1','Y2']; sites=['Oral','E','S','SI','LI']
fig=plt.figure(figsize=(5885815/914400,3554095/914400))
gray='#56636b';rust='#934735'
def text(x,y,s,**kw):fig.text(x,y,s,va='center',fontsize=7,**kw)
def block(x,y,w,h,color,edge):
    fig.add_artist(Rectangle((x,y),w,h,facecolor=color,edgecolor=edge,linewidth=.41,transform=fig.transFigure))
text(.015,.965,'(a)',weight='bold');text(.057,.965,'两菌在消化道各部位的分布')
for i,(color,label) in enumerate([(gray,'瘤胃乳杆菌'),(rust,'肠道氨基酸球菌')]):
    yy=.972-.036*i;block(.725,yy-.007,.016,.013,color,color);text(.752,yy,label)
centers=[.206,.348,.487,.654,.874]
for x,site,lab in zip(centers,sites,['口腔','食管','胃','小肠','大肠']):
    text(x,.891,lab,ha='center')
    g=m[m.site==site];text(x,.547,f'{(g[sp]>0).all(axis=1).sum()}/{len(g)}',ha='center')
    for i,an in enumerate(animals):
        rows=g[g.animal==an].sort_values('cm',kind='stable')
        for j,(_,r) in enumerate(rows.iterrows()):
            xx=x+.024*(j-(len(rows)-1)/2)
            for k,col in enumerate([gray,rust]):
                block(xx-.009,.823-.066*i-.014*k,.018,.014,col if r[sp[k]]>0 else 'white','#87929a')
for i,an in enumerate(animals):text(.033,.829-.066*i,an)
text(.03,.547,'共同存在')
text(.015,.447,'(b)',weight='bold');text(.057,.447,'大肠7个位置的相对丰度')
handles=[Line2D([],[],color=gray,marker='o',ms=3,lw=.9),Line2D([],[],color=rust,marker='s',mfc='white',ls='--',ms=3,lw=.9)]
fig.legend(handles,['瘤胃乳杆菌','肠道氨基酸球菌'],loc='center right',bbox_to_anchor=(.99,.45),ncol=2,prop={'family':cn,'style':'normal','size':7},frameon=False,handlelength=1.9,columnspacing=1)
for i,an in enumerate(animals):
    ax=fig.add_axes([.078+.239*i,.117,.174,.221]);g=m[(m.animal==an)&(m.site=='LI')].sort_values('cm')
    assert len(g)==7
    for j,key in enumerate(sp):ax.plot(g.cm,g[key]*100,color=[gray,rust][j],lw=1,ls=['-','--'][j],marker=['o','s'][j],ms=3,mfc=[gray,'white'][j],mew=.65)
    ax.set(xlim=(-1,57),ylim=(0,.016),xticks=[1,19,37,55],yticks=[0,.005,.010,.015])
    ax.tick_params(length=2.5,pad=1.7,width=.55,labelleft=not i)
    if not i:ax.set_ylabel('相对丰度（%）',fontsize=7,labelpad=2)
    ax.set_title(an,fontsize=7,pad=6)
text(.53,.032,'大肠采样位置（cm）',ha='center')
out=root/'figures'
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out/'Figure_3.pdf',dpi=550)
fig.savefig(out/'Manuscript_Figure_3.png',dpi=550)
plt.close(fig)
