from solver import *
import pandas as pd
def read(f):return pd.read_csv(f+'.csv')
for name,group in [('primary',['mode','method']),('removal',['mode','method']),('green',['f','mode','method']),('large',['n','method'])]:
 if not __import__('os').path.exists(name+'.csv'):continue
 t=read(name)
 print(name,t.groupby(group).agg({'ok':['sum','count'],'checks':'median','batches':'median','ms':'median','newton_at':lambda x:sum(x>0),'lean_at':lambda x:sum(x>0)}).round(2).to_string())
