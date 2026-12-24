from study import *
def ablate(spec):
 f,s=spec
 p=Model(f,s,4,128)
 return list(record(p,f,s,128,['clean','one16','one32','all32','periodic','two'],['Switch','WholeN','LeanN','Whole','Newton']))
def tolerance(spec):
 f,s=spec
 p=Model(f,s,4,96)
 group=[]
 for tol in [1e-5,1e-7,1e-9]:
    for name in ['Switch','AAoptD','AAP','Whole']:
        x,r=solve(p,name,'one32',s,tol=tol)
        group.append(dict(f=f,seed=s,tol=tol,method=name,**r))
 return group
if __name__=='__main__':
 with Pool(5) as pool:
    write('matched',pool.imap(ablate,itertools.product(['Exp','Critical','Rational','Sine','Hetero'],range(850,880))))
    write('tolerance',pool.imap(tolerance,itertools.product(['Gauss','Critical','Poly'],range(880,910))))
