"""Plot the three exact threshold comparisons using only the stated routing weights."""
from math import sqrt
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
mpl.rcParams.update({"font.family":"DejaVu Serif","pdf.fonttype":42,"font.size":9,
                     "mathtext.fontset":"dejavuserif"})
def threshold(x,d):
    return 2/(2-3*x+sqrt(d*d*(2-x)**2+9*x*x*(1-d*d)))
rows=[("Dense together","HHLL",.06,.5), ("Dense split","HLHL",.37,.5),
      ("Uniform","UUUU",.06,0)]
fig=plt.figure(figsize=(6.35,2.31))
ax=fig.add_axes([0,0,1,1])
ax.set(xlim=(0,635), ylim=(0,231))
ax.set_aspect("equal")
ax.axis("off")
def x_at(a):return 256+350*(a-.65)/.38
ax.text(2,211,"Stock layout",weight="bold",va="center")
ax.text(116,211,"Pairs",weight="bold",va="center")
ax.text(257,211,r"Critical mean density $a_*$",weight="bold",va="center")
for label,pos,marker,color in [('M/M',495,'o','black'),('M/D',575,'s','white')]:
    ax.plot(pos,211,marker=marker,ms=5.7,markeredgecolor='black',mfc=color)
    ax.text(pos+12,211,label,va='center')
for a in (.7,.8,.9,1.):
    X=x_at(a)
    ax.plot([X,X],[29,193],lw=.65,color='.83')
    ax.text(X,11,f'{a:.2f}',ha='center',va='center')
ax.plot([256,606],[29,29],color='black',lw=.7)
for (title,stock,x,d),y in zip(rows,[164,110,56]):
    ax.text(2,y,title,va='center',fontsize=8.6)
    for h in (126,197):
        ax.plot([h,h+30],[y,y],color='black',lw=2,zorder=1)
    for j,k in enumerate(stock):
        h=126+(j%2)*30+71*(j//2)
        ax.add_patch(Circle((h,y),10.7,fc=dict(H='.1',L='1',U='.73')[k],ec='black',lw=.8,zorder=2))
        ax.text(h,y,str(j),ha="center",va="center",color='white' if k=='H' else 'black',fontsize=8)
    aa,bb=threshold(x,d),threshold(4/15,d)
    u,v=x_at(aa),x_at(bb)
    print(title,f'{aa:.10f}',f'{bb:.10f}')
    ax.plot([u,v],[y,y],color='.4',lw=1,zorder=1)
    ax.plot(v,y,'s',ms=8 if d==0 else 6,mec='black',mfc='white',zorder=2)
    ax.plot(u,y,'o',ms=4.4 if d==0 else 6,mec='black',mfc='black',zorder=3)
    if d==0:ax.text(u-14,y,"1.000000",va='center',ha='right',fontsize=8.6)
    else:
        ax.text(u,y+15,f'{aa:.6f}',va='center',ha='center',fontsize=8.6)
        ax.text(v,y-15,f'{bb:.6f}',va='center',ha='center',fontsize=8.6)
fig.savefig(Path(__file__).resolve().parents[1]/"alignment.pdf",metadata={'CreationDate':None})
