"""Additional exploratory analysis after reviewing Table 13. No new solver runs."""
from analysis_v3 import read
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, rankdata
def holm(p):
    order=np.argsort(p)
    out=np.empty(len(p))
    out[order]=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    return out
d=read('serial')
assert d.ok.all() and len(d)==450
old=read('paired')
a=[]
for mode,g in d.groupby('mode'):
    for metric in ['ms','batches']:
        t=g.pivot(index='seed',columns='method',values=metric)
        assert len(t)==30
        diff=t.WholeN-t.LeanN
        lo,hi=np.quantile(np.random.default_rng(42).choice(diff,(10000,30)).mean(1),[.025,.975])
        nz=diff[diff!=0]
        w=rankdata(abs(nz))
        a.append(dict(mode=mode,metric=metric,baseline='WholeN',win=sum(diff>0),tied=sum(diff==0),save=diff.mean(),low=lo,high=hi,rb=(np.sign(nz)@w)/sum(w) if len(nz) else 0,p=wilcoxon(diff).pvalue if len(nz) else 1))
df=pd.concat([old.assign(candidate='Switch'),pd.DataFrame(a).assign(candidate='LeanN')],ignore_index=True)
df.rename(columns={'adj':'original_holm24'},inplace=True)
df['holm30']=holm(df.p.to_numpy())
assert np.allclose(holm(old.p.to_numpy()),old.adj)
df.to_csv('posthoc.csv',index=False)
print(df.tail(6).to_string(index=False))
