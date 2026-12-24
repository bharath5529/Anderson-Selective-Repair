from solver import *
import pandas as pd
from scipy.stats import wilcoxon,rankdata
read=lambda file:pd.read_csv(file+'.csv')
def paired():
    t=read('serial')
    assert len(t)==450
    out=[]
    for mode,d in t.groupby('mode'):
        print(mode,d.groupby('method').agg({'ms':'median','batches':'median','ok':'sum'}).round(3))
        for metric in ['ms','batches']:
            T=d.pivot(index='seed',columns='method',values=metric)
            for name in ['LeanN','WholeN','Newton','Whole']:
                diff=T[name]-T.Switch
                low,high=np.percentile(np.random.default_rng(42).choice(diff,(10000,len(diff))).mean(1),[2.5,97.5])
                nz=diff[diff!=0]
                ranks=rankdata(abs(nz))
                effect=(np.sign(nz)@ranks)/sum(ranks) if len(nz) else 0
                out.append(dict(mode=mode,metric=metric,baseline=name,win=sum(diff>0),tied=sum(diff==0),save=diff.mean(),low=low,high=high,rb=effect,p=wilcoxon(diff).pvalue if len(nz) else 1))
    out=pd.DataFrame(out).sort_values('p')
    out['adj']=np.minimum(1,np.maximum.accumulate(out.p*np.arange(len(out),0,-1)))
    out.to_csv('paired.csv',index=False)
    print(out.query("metric=='ms'").round(4).to_string(index=False))
if __name__=='__main__':paired()
