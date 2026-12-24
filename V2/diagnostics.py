from model import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
Path('diagnostics').mkdir(exist_ok=True)
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
def export(name,x,y,title):
    plt.xlabel(x);plt.ylabel(y);plt.title(title);plt.tight_layout()
    plt.savefig('diagnostics/'+name+'.pdf');plt.close()
s=pd.read_csv('scaling.csv')
for key in ('ACSA','Whole','Six','Picard'):
 a=s.query("mode=='single' and n==128 and method==@key").sort_values('m')
 plt.plot(a.m,a.kib,marker='o',label=key)
plt.legend();export('memory','State count','Peak traced solve allocations (KiB)','Gaussian kernel, 128 nodes, one biased component')
b=pd.read_csv('bounds.csv')
for key in ('ACSA','Whole'):
 d=b[b.method==key]
 plt.loglog(d.gap,d.bound,'.',label=key,alpha=.4)
plt.legend();plt.plot([1e-13,1],[1e-13,1],'k--');export('bound','Weighted gap to reference','Certified score (exact arithmetic)','Discrete error checks including capped solves')
a=pd.read_csv('stats.csv').query('metric=="ms" and baseline=="Whole"').sort_values('mean_save')
plt.errorbar(a.mean_save,a['mode'],xerr=[a.mean_save-a.lo,a.hi-a.mean_save],fmt='ko');plt.axvline(0,color='.6',ls='--')
export('intervals','Mean time saved by ACSA (ms), paired 95% intervals','','Whole-vector safeguard minus ACSA at 128 nodes')
a=pd.read_csv('noise.csv').query('method=="ACSA"').pivot(index='seed',columns='amp',values='batches')
plt.imshow(a,aspect='auto',cmap='viridis');plt.yticks(range(0,30,5),range(100,130,5));plt.xticks(range(8),range(-8,0));plt.colorbar(label='Equivalent kernel batches')
export('noise_map','Log₁₀ noise standard deviation','Seed','ACSA on rational kernels')
p=Model('Hetero',312,8,128,.91)
x=p.start.copy();H=[]
for i in range(60):
 y=p.map(x);H.append(p.C@np.max(abs(y-x),axis=1)/p.d);x=y
plt.imshow(np.log10(np.array(H).T),aspect='auto',cmap='magma');plt.colorbar(label='Log₁₀ scaled component bound')
export('state_bounds','Picard step','Component index','Heterogeneous coupling, seed 312')
a=pd.read_csv('grid.csv')
for key,d in a.groupby('f'):plt.loglog(d.n*d.n*d.rows,d.err,'o-',ms=3,label=key)
plt.legend(fontsize=7,ncol=2);export('cost_error','Kernel coefficients processed (n² × rows)','Maximum error','Work versus grid discrepancy')
