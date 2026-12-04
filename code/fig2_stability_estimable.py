import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':.8,
 'xtick.major.width':.8,'ytick.major.width':.8,'axes.edgecolor':'#333333',
 'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})
A=json.load(open('results_A.json'))['A']; B=json.load(open('results_B.json'))['B']
LBL={'ANOVA':'ANOVA F','mRMR':'mRMR','ReliefF':'ReliefF','LASSO':'LASSO','RF':'RF'}
COL={'ANOVA':'#2a78d6','mRMR':'#eb6834','ReliefF':'#1baf7a','LASSO':'#eda100','RF':'#e87ba4'}
MK={'ANOVA':'o','mRMR':'s','ReliefF':'^','LASSO':'D','RF':'v'}
KS=[10,25,50,100]

# LASSO is estimable only where the fitted model retained >= k non-zero coefficients
# in all 30 subsamples: GSE28497 k = 10, 25, 50 (not 100); GSE71935 at no k.
PANELS=[(A,'(A) GSE28497','7-class pediatric ALL, n = 281',['ANOVA','mRMR','ReliefF','LASSO','RF'],{'LASSO':[100]}),
        (B,'(B) GSE71935','JMML vs normal, n = 46',       ['ANOVA','mRMR','ReliefF','RF'],       {})]

fig,axes=plt.subplots(1,2,figsize=(7.2,3.0),sharey=True)
for ax,(R,nm,sub,METH,OPEN) in zip(axes,PANELS):
    ends=[]
    for m in METH:
        v=[R['within'][m][str(k)]['kuncheva'] for k in KS]
        op=OPEN.get(m,[])
        solid=[i for i,k in enumerate(KS) if k not in op]
        ax.plot(range(len(KS)),v,color=COL[m],lw=1.8,zorder=3,
                linestyle='-' if not op else '-')
        ax.plot(solid,[v[i] for i in solid],color=COL[m],marker=MK[m],ms=4.2,lw=0,
                markeredgecolor='white',markeredgewidth=.7,clip_on=False,zorder=4)
        for i,k in enumerate(KS):
            if k in op:
                ax.plot([i],[v[i]],marker=MK[m],ms=4.6,lw=0,markerfacecolor='white',
                        markeredgecolor=COL[m],markeredgewidth=1.3,clip_on=False,zorder=4)
        ends.append([v[-1],m])
    ends.sort(key=lambda z:z[0]); MIN=.052
    for i in range(1,len(ends)):
        if ends[i][0]-ends[i-1][0]<MIN: ends[i][0]=ends[i-1][0]+MIN
    off=(ends[-1][0]-1.0)
    if off>0:
        for e in ends: e[0]-=off
    for yy,m in ends:
        ax.annotate(LBL[m],(len(KS)-1,yy),xytext=(6,0),textcoords='offset points',
                    fontsize=7,color=COL[m],va='center',fontweight='bold',annotation_clip=False)
    ax.set_xticks(range(len(KS))); ax.set_xticklabels(KS)
    ax.set_xlabel('Signature size $k$ (probes)')
    ax.set_ylim(0,1.0); ax.set_xlim(-.15,len(KS)-1+.02)
    ax.grid(axis='y',color='#E6E6E6',lw=.7,zorder=0); ax.set_axisbelow(True)
    for s in ['top','right']: ax.spines[s].set_visible(False)
    ax.set_title(f'{nm}\n{sub}',fontsize=8.5,pad=6)

axes[0].set_ylabel('Kuncheva stability index')
axes[0].text(0.03,0.055,'open symbol: $k$ exceeds the\nnumber of retained features',
             transform=axes[0].transAxes,fontsize=6.1,color='#555555',va='bottom',ha='left',style='italic')
axes[1].text(0.03,0.055,'LASSO not estimable at any $k$\n(median 2 non-zero coefficients)',
             transform=axes[1].transAxes,fontsize=6.1,color='#555555',va='bottom',ha='left',style='italic')
for ax in axes: ax.margins(x=.30)
fig.tight_layout(); fig.subplots_adjust(right=.88)
fig.savefig('figs/Figure2.png',dpi=400,bbox_inches='tight')
fig.savefig('figs/Figure2.tif',dpi=400,bbox_inches='tight'); plt.close(fig)
from PIL import Image
print('Figure2', Image.open('figs/Figure2.png').size)
