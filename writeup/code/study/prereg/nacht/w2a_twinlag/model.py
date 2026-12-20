import sys, math
def mob(n):
    r,d=1,2
    while d*d<=n:
        if n%d==0:
            n//=d
            if n%d==0: return 0
            r=-r
        d+=1
    return -r if n>1 else r
def I(n): return sum(mob(k)*2**(n//k) for k in range(1,n+1) if n%k==0)//n
def load(fn,NMIN=17):
    mods=[]
    for line in open(fn):
        L=line.split(); d=int(L[0]); D=int(L[1]); Phi=int(L[2]); npr=int(L[3]); r=int(L[4]); degs=[int(x) for x in L[5:5+r]]
        bars=[i for i,x in enumerate(L) if x=='|']
        C=[float(x) for x in L[bars[1]+1:]]
        w=1.0
        for e in degs: w/= (2**e-2)
        mods.append(dict(d=d,D=D,Phi=Phi,npr=npr,w=w,C=C,degs=degs))
    return mods
def Cf(mod,a,b,NMIN=17):
    return mod['C'][(a-NMIN)*4+(b-a)]
def covsum(mods,a,b,T,Dmin=2):
    return sum(m['w']/m['Phi']*Cf(m,a,b) for m in mods if Dmin<=m['D']<=T)
def perdeg(mods,a,b):
    out={}
    for m in mods: out[m['D']]=out.get(m['D'],0)+m['w']/m['Phi']*Cf(m,a,b)
    return out
