import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json,math
import numpy as np
from fractions import Fraction as Q
blue,teal,rose='#244464','#008575','#b44131'
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,
 'axes.labelcolor':blue,'axes.edgecolor':'#9db3bf','text.color':blue,
 'xtick.color':blue,'ytick.color':blue,'legend.frameon':False})
fig,(ax,bx)=plt.subplots(1,2,figsize=(10,3.8),gridspec_kw={'width_ratios':[1,1.55]},layout='constrained')
t=np.pi*(.75-np.arange(12)/6)
X=np.cos(t);Y=np.sin(t)
for i in range(12):
    j=(i+1)%12
    c=rose if i in (0,4) else '#7892a5'
    ax.annotate('',(X[j],Y[j]),(X[i],Y[i]),arrowprops=dict(arrowstyle='-|>',lw=2.3 if i in (0,4) else 1.3,color=c,shrinkA=9,shrinkB=9))
    if i in (0,4):
        ax.text(.60*(X[i]+X[j]),.60*(Y[i]+Y[j]),'$r$',color=c,ha='center',va='center',fontsize=14)
    ax.scatter(X[i],Y[i],s=172,c=blue if i in (0,2,4,6,8,11) else 'white',edgecolor=blue,lw=1.5,zorder=5)
ax.set(xlim=(-1.28,1.28),ylim=(-1.28,1.28),aspect=1)
ax.axis('off')
ax.text(0,0,'$d=4$\n$2n=12$',ha='center',va='center',fontsize=16)
ax.set_title('A    A half-filled ring',loc='left',fontweight='bold',fontsize=12,pad=10)
bx.set_title('B    Added flow for one extra site',loc='left',fontweight='bold',fontsize=12,pad=10)
def val(coeffs,x):
    y=0
    for a in coeffs[::-1]:y=a+x*y
    return y
records=json.load(open('current.json'))[-6:]
for a,c,o in [(1,blue,'o'),(3,teal,'s'),(7,rose,'^')]:
    r=Q(a,10)
    J=[float(r*val(u,r)/(2*val(v,r))) for _,_,u,v in records]
    bx.semilogy(range(1,6),np.diff(J),o+'-',color=c,lw=1.8,ms=6,label=f'$r={a/10}$')
bx.set(xticks=range(1,6),xlabel='Starting separation $d$',ylabel='$J_{6,d+1}-J_{6,d}$',ylim=(.00008,.055))
bx.grid(axis='y',color='#deebed',lw=.7)
bx.legend(loc='lower left',ncol=2)
fig.savefig('spacing.png',dpi=190)
