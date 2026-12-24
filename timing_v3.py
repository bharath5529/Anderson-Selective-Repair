from study import *
def timed():
    for s in range(1000,1030):
        p=Model('Gauss',s,4,1024,.83)
        yield list(record(p,'Gauss',s,1024,['fp32ls','one32','one16'],['Whole','WholeN','LeanN','Switch','Newton'],3))
if __name__=='__main__':write('serial',timed())
