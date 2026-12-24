from analysis_v3 import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from pathlib import Path
Path('figures').mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
def save(n):
    for ext in ['pdf','png']:plt.savefig('figures/'+n+'.'+ext,dpi=300,bbox_inches='tight',pad_inches=.06)
    plt.close()
fig,ax=plt.subplots(figsize=(9,2.25));ax.set(xlim=(0,10),ylim=(0,3));ax.axis('off')
for x,txt in [(.1,'Adaptive repair\nACSA'),(3.8,'Fixed-depth repair\nLean'),(7.5,'Guarded\nNewton–Krylov')]:
 ax.add_patch(FancyBboxPatch((x,1),2.25,1,boxstyle='round,pad=.04',fc='.95',ec='.15'))
 ax.text(x+1.125,1.5,txt,ha='center',va='center',fontsize=11)
def arrow(x,y,u,v):
 ax.annotate('',(u,v),(x,y),arrowprops={'arrowstyle':'->','color':'black','lw':1.3})
arrow(2.42,1.5,3.72,1.5);arrow(6.1,1.5,7.43,1.5)
ax.text(3.08,1.74,'Repair\ntrigger',ha='center',fontsize=9);ax.text(6.76,1.74,'Slow\nprogress',ha='center',fontsize=9)
ax.plot([1.22,1.22,8.62],[.92,.37,.37],color='k');arrow(8.62,.37,8.62,.94)
ax.text(5,.45,'Slow progress takes priority at every eligible update',ha='center',fontsize=10)
save('policy')
F,axs=plt.subplots(1,2,figsize=(8.7,2.7),layout='constrained')
p=read('primary');v=p[p.method=='Switch'];R=read('removal')
labels=['Clean','LS32','One32','All32','One16']
x=np.arange(5)
a=v.groupby('mode').newton_at.apply(lambda z:sum(z>0)).reindex(['clean','fp32ls','one32','all32','one16'])
axs[0].bar(x,a,color='.25');axs[0].set_xticks(x,labels);axs[0].set_ylabel('Newton switches out of 300')
for j,n in enumerate(a):axs[0].text(j,n+3,str(n),ha='center',fontsize=9)
axs[0].set_ylim(0,180)
r=R.groupby(['mode','method']).batches.median().unstack().loc[['one16','one32','periodic'],['Switch','NoLean','NoNewton']]
r.index=['One16','One32','Periodic']
r.plot.bar(ax=axs[1],rot=0,color=['k','.5','.82']);axs[1].set_ylabel('Median batches')
save('transitions')
F,axs=plt.subplots(1,2,figsize=(8.7,2.9),layout='constrained')
g=read('green_grid')
for x,group in g.groupby('theta'):
 axs[0].loglog(group.n,group.err,{'o':'ko-','v':'kv--','s':'ks:'}[{.35:'o',.5:'v',.7:'s'}[x]],label='a = '+str(x))
axs[0].legend();axs[0].set(xlabel='Interior nodes',ylabel='Maximum error',title='Bratu lower branch')
a=read('green');a=a[a.method.isin(['Whole','Switch','Newton','AAP']) & (a['mode']=='all32')]
a.groupby(['f','method']).checks.median().unstack().plot.bar(ax=axs[1],rot=0,color=['.7','.4','k','white'],edgecolor='k')
axs[1].set(xlabel='',ylabel='Median coupled checks',title='All rows in binary32',ylim=(0,33));axs[1].legend(ncol=2,fontsize=9)
save('independent')
F,axs=plt.subplots(1,2,figsize=(8.7,2.95),layout='constrained')
d=read('serial');T=d[d['mode']=='one16'].pivot(index='seed',columns='method',values='ms')
for j,k in enumerate(['LeanN','Newton','WholeN','Whole']):
 v=T[k]-T.Switch
 axs[0].scatter(v,j+np.arange(30)%5*.06-.12,s=8,c='.55')
 axs[0].plot(v.mean(),j,'kD',ms=5)
axs[0].set_yticks(range(4),['LeanN','Newton','WholeN','Whole']);axs[0].axvline(0,color='k',ls='--',lw=1)
axs[0].set(xlabel='Baseline time minus Switch time (ms)',title='One16 at 1,024 nodes')
g=read('large')
for k,lin in zip(['Switch','Whole','Lean','Newton','AAP'],['ko-','kv--','kD:','k^-.' ,'ks-']):
 a=g[g.method==k].groupby('n').ms.median()
 axs[1].semilogy([1,2,3],a,lin,label=k,ms=4,lw=1)
axs[1].set_xticks([1,2,3],['1,024','2,048','4,096']);axs[1].set(xlabel='Nodes',ylabel='Median time (ms)',title='One32 across three families')
axs[1].legend(fontsize=8,loc='upper left');save('runtime')
