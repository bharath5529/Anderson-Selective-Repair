from model import *
import pandas as pd
from scipy.stats import friedmanchisquare,wilcoxon,rankdata
d=pd.read_csv('timing.csv')
print(d.groupby(['mode','method'])[['ms','ok','batches','checks']].median().round(3))
rows=[]
for mode,sub in d.groupby('mode'):
 for metric in ['ms','batches']:
    T=sub.pivot(index='seed',columns='method',values=metric)
    omnibus=friedmanchisquare(*T.values.T)
    for col in T.drop(columns='ACSA'):
        delta=T[col]-T.ACSA
        ranks=rankdata(abs(delta[delta!=0]))
        rb=(np.sign(delta[delta!=0])@ranks)/sum(ranks)
        ci=np.percentile(np.random.default_rng(42).choice(delta,(10000,len(delta))).mean(1),[2.5,97.5])
        rows.append(dict(mode=mode,metric=metric,baseline=col,stat=omnibus.statistic,friedman_p=omnibus.pvalue,mean_save=delta.mean(),lo=ci[0],hi=ci[1],p=wilcoxon(delta).pvalue,rb=rb,wins=sum(delta>0)))
s=pd.DataFrame(rows).sort_values('p')
s['holm']=np.minimum(1,np.maximum.accumulate(s.p*np.arange(len(s),0,-1)))
s.to_csv('stats.csv',index=False)
print(s[s.baseline=='Whole'].round(5).to_string(index=False))
print(d.ok.sum())
