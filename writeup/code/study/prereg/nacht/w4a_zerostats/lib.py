import math
def load(fn):
    d={}
    for l in open(fn):
        p=l.split()
        if not p: continue
        t=p[0]
        if t in ('G','H1','PC','NN','HO','S1','S2','S4','T3','TR','SEC','ARC'):
            d[(t,int(p[1]),int(p[2]))]=list(map(float,p[3:]))
        elif t=='XA':
            d[('XA',int(p[1]),int(p[2]),int(p[3]))]=list(map(float,p[4:]))
        elif t=='XG':
            d[('XG',int(p[1]),int(p[2]))]=list(map(float,p[3:]))
    return d
def merge(ds):
    out={}
    for d in ds:
        for k,v in d.items():
            if k in out: out[k]=[a+b for a,b in zip(out[k],v)]
            else: out[k]=list(v)
    return out
def summ(d,N,c):
    if ('G',N,c) not in d: return None
    w,w2=d[('G',N,c)]
    r={}
    r['w']=w; r['neff']=w*w/w2
    s1=d[('S1',N,c)]; s2=d[('S2',N,c)]
    r['Es']=[(s1[2*m]/w, s1[2*m+1]/w) for m in range(len(s1)//2)]
    r['E2']=[x/w for x in s2]
    if ('S4',N,c) in d: r['E4']=[x/w for x in d[('S4',N,c)]]
    r['tr4']=d[('TR',N,c)][0]/w; r['tr6']=d[('TR',N,c)][1]/w
    r['sec']=[x/w for x in d[('SEC',N,c)]]
    h=d[('H1',N,c)]; nb=len(h)
    r['rho']=[x/w*nb/N for x in h]
    nn=d[('NN',N,c)]; r['nn']=[x/w for x in nn]
    ho=d[('HO',N,c)]; r['ho']=[x/w for x in ho]
    pc=d[('PC',N,c)]; r['pc']=[x/w*len(pc)/(N*(N-1)) if N>1 else 0 for x in pc]
    a=d[('ARC',N,c)]
    r['arc']=[(a[4*i]/w,a[4*i+1]/w,a[4*i+2]/w,a[4*i+3]/w) for i in range(4)]
    return r
