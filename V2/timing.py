from run import *
import tracemalloc
def serial():
    for m,n in [(v,128) for v in (4,8,16,32,64)]+[(4,v) for v in (32,64,256,512,1024,2048)]:
        p=Model('Gauss',222,m,n,.8)
        for mode in ['clean','single']:
            methods=['Picard','Whole','ACSA','Six']
            for name in np.random.default_rng(m+n).permutation(methods):
                times=[]
                for rep in range(3):
                    _,r=solve(p,name,mode,seed=222)
                    times.append(r['ms'])
                tracemalloc.start()
                solve(p,name,mode,seed=222)
                _,peak=tracemalloc.get_traced_memory()
                tracemalloc.stop()
                r['ms']=np.median(times)
                yield [dict(m=m,n=n,mode=mode,method=name,kib=peak/1024,**r)]
def matched():
    for s in range(300,330):
        for mode in ['clean','single','two','periodic']:
            p=Model('Hetero',s,8,128,.91)
            methods=['Picard','Whole','ACSA','Six','Newton']
            for name in np.random.default_rng(s).permutation(methods):
                times=[]
                for rep in range(3):
                    _,r=solve(p,name,mode,seed=s,amp=-.002)
                    times.append(r['ms'])
                r['ms']=np.median(times)
                yield [dict(seed=s,mode=mode,method=name,**r)]
if __name__=='__main__':
    write('timing',matched())
    write('scaling',serial())
