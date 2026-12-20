import math
NMIN=10
def mob(n):
    r,d=1,2
    while d*d<=n:
        if n%d==0:
            n//=d
            if n%d==0: return 0
            r=-r
        d+=1
    return -r if n>1 else r
def I3(n): return sum(mob(k)*3**(n//k) for k in range(1,n+1) if n%k==0)//n
def load3(fns):
    mods=[]
    for fn in fns:
        for line in open(fn):
            L=line.split(); D=int(L[0]); Phi=int(L[1]); r=int(L[4]); degs=[int(x) for x in L[5:5+r]]
            bars=[i for i,x in enumerate(L) if x=='|']
            Ce=[float(x) for x in L[bars[0]+1:bars[1]]]; Co=[float(x) for x in L[bars[1]+1:]]
            w=1.0
            for e in degs: w/=3**e-2
            mods.append((D,w/Phi,Ce,Co))
    return mods
def perdeg3(mods,a,b,which='even'):
    out={}
    for D,wp,Ce,Co in mods:
        k=(a-NMIN)*6+(b-a); v=Ce[k] if which=='even' else (Ce[k]+Co[k] if which=='all' else Co[k])
        out[D]=out.get(D,0)+wp*v
    return out
def cut(pd,T):
    s=0
    for D,v in pd.items():
        if D<=math.floor(T): s+=v
        elif D==math.floor(T)+1: s+=(T-math.floor(T))*v
    return s
def pred3(mods,a,b,T,M1,Va,Vb,which='even'):
    return 4*M1/(I3(a)*I3(b))*cut(perdeg3(mods,a,b,which),T)/math.sqrt(Va*Vb)
