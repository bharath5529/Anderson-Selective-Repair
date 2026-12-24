from study import *
import pandas as pd
def replay():
    old=pd.read_csv('V2/recovery.csv')
    for (f,s,mode),g in old.groupby(['f','seed','mode']):
        s=int(s)
        p=Model(f,s,8 if s>=400 else 4,64)
        group=[]
        for method in ['Switch','WholeN','Newton','LeanN']:
            x,r=solve(p,method,mode,s,amp=-.005 if s>=400 else .01)
            group.append(dict(f=f,seed=s,mode=mode,original_records=len(g),method=method,**r))
        yield group
if __name__=='__main__':
 write('replay',replay())
 print(pd.read_csv('replay.csv').groupby('method').agg({'ok':['count','sum'],'original_records':'sum','checks':'median','newton_at':lambda x:sum(x>0)}))
