import math, sys; sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w2a_twinlag')
from predict import I, M1
NMIN=14; ML=13
def loadL(fn):
    mods=[]
    for line in open(fn):
        L=line.split(); D=int(L[1]); Phi=int(L[2]); r=int(L[4]); degs=[int(x) for x in L[5:5+r]]
        bars=[i for i,x in enumerate(L) if x=='|']; C=[float(x) for x in L[bars[1]+1:]]
        w=1.0
        for e in degs: w/=2**e-2
        mods.append((D,w/Phi,C))
    return mods
def perdegL(mods,a,b):
    out={}
    for D,wp,C in mods: out[D]=out.get(D,0)+wp*C[(a-NMIN)*(ML+1)+(b-a)]
    return out
def cut(pd,T):
    s=0
    for D,v in pd.items():
        if D<=math.floor(T): s+=v
        elif D==math.floor(T)+1: s+=(T-math.floor(T))*v
    return s
def predL(mods,a,b,T,Va,Vb):
    return 4*M1(a,b)/(I(a)*I(b))*cut(perdegL(mods,a,b),T)/math.sqrt(Va*Vb)
