import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=pd.read_csv('fresh.csv')
assert len(d)==1080 and d.ok.all() and not d.bad.any()
assert d.groupby(['f','seed','method']).size().eq(3).all()
t=d.groupby(['f','seed','method']).ms.median().unstack()
print(t.groupby(level=0).median())
rows=[]
for f,g in t.groupby(level=0):
    assert len(g)==30
    for b,m in [('WholeN','LeanN'),('WholeN','Switch'),('LeanN','Switch'),('Newton','Switch')]:
        z=(g[b]-g[m]).to_numpy()
        low,high=np.percentile(np.random.default_rng(3011).choice(z,(10000,len(z))).mean(1),[2.5,97.5])
        rows.append(dict(f=f,base=b,method=m,wins=sum(z>0),mean_ms=z.mean(),low=low,high=high,p=wilcoxon(z).pvalue if any(z) else 1))
r=pd.DataFrame(rows).sort_values('p')
r['holm']=np.minimum(1,(r.p*np.arange(len(r),0,-1)).cummax())
r=r.sort_index()
print(r.to_string(index=False))
r.to_csv('contrasts.csv',index=False)
fig,axes=plt.subplots(1,3,figsize=(8.2,2.65),sharey=True,layout='constrained')
for ax,(f,g) in zip(axes,t.groupby(level=0)):
    ax.axvline(0,ls='--',c='grey',lw=.8)
    for j,(b,m) in enumerate([('WholeN','LeanN'),('WholeN','Switch'),('LeanN','Switch'),('Newton','Switch')]):
        z=r[(r.f==f)&(r.base==b)&(r.method==m)].iloc[0]
        ax.scatter(g[b]-g[m],3-j+np.linspace(-.16,.16,30),s=6,c='#98a6b2')
        ax.plot([z.low,z.high],[3-j]*2,'k-',lw=2)
        ax.scatter([z.mean_ms],[3-j],marker='D',s=18,c='k',zorder=5)
    ax.set_title(dict(Exp='Exponential',Gauss='Gaussian',Rational='Rational')[f],fontsize=11)
    ax.set_yticks(range(4),['Newton − Switch','LeanN − Switch','WholeN − Switch','WholeN − LeanN'],fontsize=9)
    ax.tick_params(axis='x',labelsize=8)
    ax.spines[['right','top']].set_visible(False)
    ax.set_ylim(-.45,3.45)
fig.supxlabel('Paired time difference (ms)',fontsize=10)
fig.savefig('timing.png',dpi=300)
