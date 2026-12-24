from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from solver import Model,solve,np,csv
def timed(file,configs,reps):
    with open(file+'.csv','x',newline='') as out:
        w=None
        for f,s,n,methods in configs:
            p=Model(f,s,4,n,.83)
            rng=np.random.default_rng(s+345)
            for rep in range(reps):
                for pos,name in enumerate(rng.permutation(methods)):
                    x,r=solve(p,name,'one16',s)
                    row=dict(f=f,seed=s,n=n,rep=rep,position=pos,method=name,**r)
                    if not w:
                        w=csv.DictWriter(out,fieldnames=row)
                        w.writeheader()
                    w.writerow(row)
                out.flush()
            del p
if __name__=='__main__':
    timed('fresh',[(f,2000+i+100*j,1024,['WholeN','LeanN','Switch','Newton']) for i in range(30) for j,f in enumerate(['Gauss','Exp','Rational'])],3)
    timed('scale',[( 'Gauss',2300,n,['WholeN','LeanN','Switch']) for n in (8192,)],1)
