from solver import *
import pandas as pd
def read(f):return pd.read_csv(f+'.csv')
g=read('green')
print('application',g.groupby(['f','mode','method']).ok.sum().unstack())
print('checks',g.groupby(['f','mode','method']).checks.median().unstack())
p=read('primary')
v=p[p.method=='Switch']
print('flags',v.groupby('mode')[['events','pre','target','reject']].sum())
print(read('green_grid').tail(3))
print('matched')
m=read('matched')
print(m.groupby(['mode','method']).batches.median().unstack().round(2))
print(m.groupby(['mode','method']).ok.sum().unstack())
print('tolerance',read('tolerance').groupby(['tol','method']).ok.sum().unstack())
