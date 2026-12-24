import pandas as pd
d=pd.read_csv('stress.csv')
print(d.groupby('experiment').ok.agg(['sum','size']))
p=d[d.experiment=='precision']
print(p.groupby(['f','mode','method']).batches.median().unstack())
g=d[d.experiment=='trigger']
print(g.assign(recovery=g.newton_at>0).groupby(['f','window','factor']).agg({'recovery':'sum','batches':'median'}))
print(d[d.experiment=='love'].groupby('alpha').agg({'err':'max','checks':'median'}))
print(pd.read_csv('profile.csv').groupby(['n','mode','method'])[['block_ms','other_ms','ms']].median())
print(pd.read_csv('scale.csv')[['n','method','batches','ms','ok']])
