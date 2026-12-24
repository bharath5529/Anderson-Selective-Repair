from model import *
import pandas as pd
from scipy.stats import wilcoxon,rankdata
def read(s):return pd.read_csv(s+'.csv')
for name in ['core','lean','apps','grid','noise','timing','ablations','scaling','fresh','confirm','sweep','bounds']:
 d=read(name)
 print(name,len(d),d.ok.sum())
 if name in ['lean','confirm']:print(d.groupby(['mode','method'])[['ok','ms','batches','checks']].agg({'ok':'sum','ms':'median','batches':'median','checks':'median'}))
u=read('bounds');u=u[u.ok==1]
print('bounds',u.gap.max(),(u.bound/u.gap).median())
d=read('confirm')
rows=[]
for mode,x in d.groupby('mode'):
 for metric in ['ms','batches']:
    T=x.pivot(index='seed',columns='method',values=metric)
    for cand in ['ACSA','Lean']:
        for base in ['Whole','Picard','Newton']:
            delta=T[base]-T[cand]
            lo,hi=np.quantile(np.random.default_rng(42).choice(delta,(10000,len(delta))).mean(1),[.025,.975])
            rows.append(dict(mode=mode,metric=metric,candidate=cand,base=base,wins=int((delta>0).sum()),mean_delta=delta.mean(),lo=lo,hi=hi,p=wilcoxon(delta).pvalue))
o=pd.DataFrame(rows).sort_values('p')
o['holm']=np.minimum(1,np.maximum.accumulate(o.p*np.arange(len(o),0,-1)))
o.to_csv('confirm_stats.csv',index=False)
print(o.query("metric=='ms'").round(4).to_string(index=False))
print('ablation',read('ablations').groupby('method').batches.median())
print('success by family',read('fresh').query('ok==0').groupby('f').size())
