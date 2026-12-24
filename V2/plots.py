from model import *
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from pathlib import Path
Path('figures').mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'black','legend.frameon':False,'axes.titleweight':'bold'})
read=lambda s:pd.read_csv(s+'.csv')
c,t,g,b,a,u,v,f,z,l=[read(s) for s in ['core','timing','grid','bounds','ablations','noise','apps','fresh','scaling','confirm']]
def fig(w=8,h=2.75):return plt.subplots(1,2,figsize=(w,h),layout='constrained')
def save(s):
    plt.savefig('figures/'+s+'.png',dpi=300);plt.savefig('figures/'+s+'.pdf');plt.close()
def decorate(ax,x,y):
    ax.set_xlabel(x);ax.set_ylabel(y);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
styles=['ko-','k^--','ks:','kD-.','kv-']
F,ax=plt.subplots(figsize=(9,2.65));ax.set(xlim=(0,9),ylim=(0,3));ax.axis('off')
def box(x,y,w,t):
    ax.add_patch(FancyBboxPatch((x,y),w,.83,boxstyle='round,pad=.05',fc='#f1f2f3',ec='k'))
    ax.text(x+w/2,y+.415,t,ha='center',va='center',fontsize=10)
def arrow(x,y,X,Y):
    ax.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='->',color='k',lw=1.25))
box(.1,1.92,2.15,'Picard update y\nAnderson trial z')
box(3,1.92,2.65,'Replace rows outside\nthe admissible radius')
box(6.4,1.92,2.4,'Score the assembled\ncandidate')
box(6.4,.2,2.4,'On failure, rank rows\nby their error bounds')
box(3,.2,2.65,'Test nested replacements\n1, 2, 4, …, m rows')
box(.1,.2,2.15,'Accept a safe update\nand cache its image')
arrow(2.3,2.33,2.92,2.33);arrow(5.72,2.33,6.33,2.33);arrow(7.6,1.85,7.6,1.1)
arrow(6.32,.6,5.71,.6);arrow(2.93,.6,2.32,.6)
ax.plot([6.8,6.8,1.2],[1.86,1.5,1.5],'k-',lw=1)
arrow(1.2,1.5,1.2,1.09);ax.text(3.5,1.57,'Pass',fontsize=9)
plt.tight_layout(pad=.2);save('algorithm')
F,axs=fig()
for ax,mode in zip(axs,['clean','single']):
 p=Model('Gauss',7)
 for name,style in zip(['Picard','Whole','ACSA'],styles):
    tr=[];solve(p,name,mode,seed=7,trace=tr);st,sc,ba=np.array(tr).T
    ax.semilogy(ba,sc,style,label=name,markevery=max(1,len(st)//6),ms=4)
 ax.set_title('Clean' if mode=='clean' else 'Persistent offset');decorate(ax,'Equivalent kernel batches','Score before update')
axs[0].legend(fontsize=8);save('traces')
F,axs=fig()
for ax,mode in zip(axs,['clean','single']):
 df=c[c['mode']==mode];d=df.pivot(index=['f','seed'],columns='method',values='batches')
 success=df.pivot(index=['f','seed'],columns='method',values='ok')
 d=d.where(success==1,np.inf)
 methods=['Whole','ACSA','Six','Full','Reset']
 d=d[methods]
 with np.errstate(invalid='ignore'):
    R=d.div(d.min(axis=1),axis=0).fillna(np.inf)
 for i,name in enumerate(methods):
    x=np.linspace(1,3,121)
    ax.plot(x,[(R[name]<=r).mean() for r in x],styles[i],markevery=(i*4,22),ms=4,label=name)
 ax.set_title('Clean' if mode=='clean' else 'One biased state');ax.set_ylim(0,1.03);decorate(ax,'Factor relative to best guarded cost','Fraction of 300 cases')
axs[1].legend(ncol=2,fontsize=8,loc='lower right');save('profiles')
F,axs=fig()
for i,(family,group) in enumerate(g.groupby('f')):
 axs[0].loglog(group.n,group.err,styles[i%5],lw=1,ms=2)
axs[0].set_title('All ten grid sequences');decorate(axs[0],'Nodes','Maximum absolute error')
x=Model('Trig',71,n=32);sol=solve(x,'ACSA',tol=1e-11)[0]
for i in range(4):
 axs[1].plot(x.t,x.ex[i],color='k',lw=1.1,label='Manufactured' if i==0 else None)
 axs[1].plot(x.t[::3],sol[i,::3],'ko',mfc='white',ms=4,label='Computed' if i==0 else None)
axs[1].set_title('Trigonometric family');decorate(axs[1],'Grid location','State value');axs[1].legend(fontsize=8);save('grid')
F,axs=fig()
for ax,metric in zip(axs,['batches','ms']):
 T=t[t['mode']=='single'].pivot(index='seed',columns='method',values=metric)
 for i,name in enumerate(['Whole','Six','ACSA','Newton','Picard']):
    arr=T[name];ax.scatter(arr,np.arange(30)*.0+i+(np.arange(30)%5-2)*.064,s=9,color='.6')
    ax.plot(arr.median(),i,'kD',ms=5)
 ax.set_yticks(range(5),['Whole','One row','ACSA','Newton','Picard'])
 ax.set_xlabel('Kernel batches' if metric=='batches' else 'Time (ms)');ax.set_xlim(left=0)
 ax.set_title('Work' if metric=='batches' else 'Elapsed time')
save('paired')
F,axs=fig()
for j,(key,subset) in enumerate([('m',z[z.n==128]),('n',z[z.m==4])]):
 for i,name in enumerate(['Picard','Whole','Six','ACSA']):
    r=subset[(subset['mode']=='single')&(subset.method==name)].sort_values(key)
    axs[j].loglog(r[key],r.ms,styles[i],ms=4,label=name)
 axs[j].set_xticks(r[key],r[key],fontsize=8)
 axs[j].set_title('128 nodes' if j==0 else 'Four states');decorate(axs[j],'States' if j==0 else 'Nodes','Time (ms)')
axs[0].legend(fontsize=8);save('scale')
F,axs=fig()
for i,key in enumerate(['Whole','ACSA']):
 w=u[u.method==key].groupby('amp').batches.median()
 axs[0].semilogx(w.index,w,styles[i],ms=4,label=key)
axs[0].legend();decorate(axs[0],'Noise standard deviation','Median kernel batches')
r=a.groupby('method').batches.median().sort_values()
axs[1].barh(r.index,r,color=['black' if x=='ACSA' else '.7' for x in r.index]);axs[1].set_xlabel('Median kernel batches')
axs[0].set_title('Moving perturbations');axs[1].set_title('Component removal');save('noise')
F,axs=fig()
for ax,key in zip(axs,['H','Network']):
 T=v[v.f==key].groupby(['mode','method']).checks.median().unstack()[['Whole','ACSA']].loc[['clean','periodic','single','two']]
 T.plot.bar(ax=ax,color=['.7','k'],rot=0);ax.set_title('Radiative transfer' if key=='H' else 'Opinion model');ax.set_xlabel('');ax.set_ylabel('Median full score checks')
save('applications')
F,axs=fig()
for ax,mode in zip(axs,['clean','single']):
 T=l[l['mode']==mode].pivot(index='seed',columns='method',values='ms')
 ax.boxplot([T[m] for m in ['Whole','Picard','Newton','ACSA','Lean']],tick_labels=['Whole','Picard','Newton','ACSA','Lean'],widths=.6,medianprops={'color':'black','lw':2})
 ax.set_title('Clean' if mode=='clean' else 'Persistent offset');decorate(ax,'','Time (ms)')
save('confirm')
