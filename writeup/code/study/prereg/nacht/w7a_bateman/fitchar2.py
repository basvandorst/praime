import json,itertools,sys
from feat import split,deg,pmod,name,factor
from fitchar import mulmod,inv,tr
def sqfree(fs): return len(set(fs))==len(fs)
def fit(c,b,tab):
    fs=factor(b)
    if not sqfree(fs): return None
    opts=[range(1<<deg(P)) for P in fs]
    sols=[]
    for lams in itertools.product(*opts):
        for sig in (1,-1):
            ok=True
            for r,s in tab.items():
                x=r
                val=sig
                for P,l in zip(fs,lams):
                    y=pmod(mulmod(mulmod(x,x,P),mulmod(x,x,P),P)^pmod(c,P),P)
                    if y==0: ok=False;break
                    val*=(-1)**tr(mulmod(l,inv(y,P),P),P)
                if not ok or val!=s: ok=False;break
            if ok: sols.append((lams,sig))
    return sols
if __name__=='__main__':
    T=json.load(open(sys.argv[1]))
    nfit=nno=nskip=0
    for cs,v in sorted(T.items(),key=lambda kv:int(kv[0],16)):
        b=v['b']
        if deg(b)<1: continue
        tab={int(r):s for r,s in v['table'].items()}
        s=fit(int(cs,16),b,tab)
        if s is None: nskip+=1; continue
        if s: nfit+=1
        else: nno+=1; print('NOFIT',cs,name(b))
    print('fit',nfit,'nofit',nno,'non-squarefree b skipped',nskip)
