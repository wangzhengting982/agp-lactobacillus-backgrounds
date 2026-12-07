"""Recreate panels A–C using the archived exchange, locus and native growth tables."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch,Polygon

root=Path(__file__).resolve().parent
font_dir = Path(os.environ.get("AGP_FONT_DIR", "C:/Windows/Fonts"))
for filename in ("SIMYOU.TTF", "arial.ttf", "arialbd.ttf", "ariali.ttf"):
    path = font_dir / filename
    if path.is_file():
        font_manager.fontManager.addfont(str(path))
fonts={f.name for f in font_manager.fontManager.ttflist}
cjk=next(n for n in ("YouYuan","Noto Serif CJK SC","Microsoft YaHei","Noto Sans CJK SC") if n in fonts)
matplotlib.rcParams.update({"font.family":["Arial" if "Arial" in fonts else "DejaVu Sans",cjk],
                            "font.size":7,"axes.unicode_minus":False,"pdf.fonttype":42,"svg.fonttype":"none"})
ink="#243331";muted="#52645f";green="#557a70";rust="#ae7563";red="#ac644e"
green2="#91ada0";rust2="#c4a28d"
df=pd.read_csv(root/"uracil_gene_loci.tsv",sep="\t").set_index("gene")
pairs=pd.read_csv(root/"pairs.tsv",sep="\t")
freq=pd.read_csv(root/"exchange_frequencies.tsv",sep="\t")
n=int(freq.loc[(freq.compound=="cpd00092")&(freq.direction=="A_to_B"),"pairs"].item())
total=len(pairs)
fig=plt.figure(figsize=(5885815/914400,5885815/914400*.58),facecolor="white")
ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1000),ylim=(0,580),aspect="equal");ax.axis("off")
def txt(x,y,s,size=10,ha="center",**kw):
    kw.pop("color",None)
    ax.text(x,y,s,va="center",ha=ha,fontsize=7,color="black",**kw)
def line(x1,y1,x2,y2,**kw):
    ax.plot((x1,x2),(y1,y2),solid_capstyle="butt",c=kw.pop("c",ink),lw=kw.pop("lw",1.0),**kw)
def arrow(x1,x2,y,solid=True):
    ax.add_patch(FancyArrowPatch((x1,y),(x2,y),arrowstyle="-|>",mutation_scale=11,
        ls="-" if solid else (0,(3,2)),lw=1.4,color=ink if solid else muted))
def title(x,y,mark,name):
    txt(x,y,"("+mark.lower()+")",15,ha="left",weight="bold");txt(x+44,y,name,12,ha="left",fontfamily=cjk)
title(12,554,"A","尿嘧啶的预测交换与胞内代谢")
for x,zh,latin,strain,col in [(29,"瘤胃乳杆菌","L. ruminis","ATCC 25644",green),
                              (656,"肠道氨基酸球菌","A. intestini","RyC-MR95",rust)]:
    txt(x,519,zh,12,ha="left",fontfamily=cjk)
    txt(x,494,latin,10,ha="left",style="italic");txt(x+117,494,strain,10,ha="left",color=muted)
    line(x,479,x+315,479,c=col)
txt(500,486,"共享胞外环境",9,color=muted)
y=395
txt(59,y,"UMP",11);txt(279,y,"胞内尿嘧啶",10);txt(716,y,"胞内尿嘧啶",10);txt(946,y,"尿苷",11)
arrow(225,97,y,False);txt(161,421,"Upp",10);txt(160,370,"+ PRPP",9,color=muted)
arrow(917,773,y,False);txt(847,421,"Udp",10);txt(847,370,"+ Pi",9,color=muted)
arrow(660,552,y);arrow(445,335,y)
txt(609,418,"净释放",9,color=muted);txt(395,418,"净摄取",9,color=muted)
# Pyrimidine-2,4-dione (CID 1174). C4, C5, C6, N1, C2, N3 clockwise from top.
center=np.array([506.,402.]);radius=20.
theta=np.deg2rad([90,30,-30,-90,-150,150])
vertices=center+radius*np.column_stack((np.cos(theta),np.sin(theta)))
def bond(a,b,width=1.2):line(*a,*b,lw=width)
for a,b in zip(vertices,np.roll(vertices,-1,axis=0)):bond(a,b)
bond(vertices[1]+[-4,-2],vertices[2]+[-4,2],1.0)
for idx in (0,4):
    a=vertices[idx];vec=(a-center)/radius
    rot=np.array([vec[1],-vec[0]])*1.6
    for offset in (-rot,rot):bond(a+offset,a+vec*13+offset,1.)
    xy=a+vec*20;txt(*xy,"O",9,color=red)
for idx,s in [(3,"NH"),(5,"HN")]:
    txt(*vertices[idx],s,8,bbox={"facecolor":"white","edgecolor":"none","pad":0.4})
txt(504,356,"尿嘧啶",11,fontfamily=cjk)
txt(504,333,f"{n}/{total} 对（{n/total:.0%}）",9,color=muted)
title(12,285,"B","示例菌株的尿嘧啶相关基因位置")
title(530,285,"C","配对生长增幅")
scale=.121
def gene_track(y,strain,genes,cols):
    first,second=[df.loc[g] for g in genes]
    species_names={"L. ruminis":"瘤胃乳杆菌","A. intestini":"肠道氨基酸球菌"}
    txt(44,y+50,species_names[first.species],10,ha="left",fontfamily=cjk)
    txt(181,y+50,strain,10,ha="left",color=muted)
    for a,b in [(42,215),(239,472)]:line(a,y,b,y,c=muted,lw=.75)
    for dx in (-4,4):line(224+dx,y-5,229+dx,y+5,lw=1)
    gap=int(second.start_1based)-int(first.end_1based)-1
    txt(227,y-18,f"{gap/1000:,.1f} kb",7.7,color=muted)
    for pos,(g,row,col) in zip((118,355),zip(genes,(first,second),cols)):
        width=(int(row.end_1based)-int(row.start_1based)+1)*scale;h=6;tip=9
        a,b=pos-width/2,pos+width/2
        coords=[(a,y-h),(b-tip,y-h),(b,y),(b-tip,y+h),(a,y+h)]
        if row.strand=="-":coords=[(2*pos-x,yy) for x,yy in coords]
        ax.add_patch(Polygon(coords,closed=True,facecolor=col,edgecolor="none"))
        txt(pos,y+19,g,10.2,style="italic");txt(pos,y-19,row.locus_tag.split("_")[-1],8.2,color=muted)
gene_track(197,"ATCC 25644",("upp","pyrR"),(green,green2))
gene_track(88,"RyC-MR95",("udp","uraA"),(rust,rust2))
line(389,28,389+scale*500,28,lw=1.3);line(389,24,389,32);line(389+scale*500,24,389+scale*500,32)
txt(419,14,"500 bp",8)
# Scatter uses the native predicted values. Jitter is vertical only.
from scipy.stats import gaussian_kde
a=100*(pairs.growth_a_co/pairs.growth_a_alone-1)
b=100*(pairs.growth_b_co/pairs.growth_b_alone-1)
g=np.minimum(a,b).to_numpy()
assert len(g)==450 and not pairs.duplicated(["species_a","species_b"]).any()
q1,med,q3=np.percentile(g,[25,50,75])
points=pairs[["species_a","species_b"]].assign(gain_a_pct=a, gain_b_pct=b, pair_gain_pct=g)
points.to_csv(root/"raincloud_growth.tsv",sep="\t",index=False,float_format="%.10f")
cx=fig.add_axes([.566,.143,.402,.237])
grid=np.linspace(g.min(),g.max(),512); y=gaussian_kde(g)(grid);y=.73*y/y.max()
cx.fill_between(grid,.20,.20+y,facecolor="#adccc1",edgecolor=green,lw=.85)
cx.hlines(.055,g.min(),g.max(),color=muted,lw=.65)
cx.add_patch(plt.Rectangle((q1,0),q3-q1,.11,edgecolor=green,facecolor="white",lw=.85))
cx.vlines(med,0,.11,color="black",lw=1)
jitter=np.random.default_rng(2412).uniform(-.26,-.08,len(g))
cx.scatter(g,jitter,s=3.2,alpha=.46,linewidths=0,color=green)
cx.set(xlim=(0,26),ylim=(-.35,1.02),yticks=[],xticks=[0,5,10,15,20,25])
cx.spines[["top","left","right"]].set_visible(False)
cx.spines["bottom"].set_color(muted);cx.tick_params(axis="x",labelsize=7,length=2,width=.6,pad=2)
cx.set_xlabel("两株菌均达到的生长增幅（%）",fontsize=7,labelpad=2)
for ext in ("png","pdf","svg"):
    fig.savefig(root/("Figure_4."+ext),dpi=550,facecolor="white")
plt.close(fig)
