import math,collections
def pi2(n):
    s=0
    for d in range(1,n+1):
        if n%d: continue
        x=d;mu=1;ok=True;p=2
        while p<=x:
            if x%p==0:
                x//=p;mu=-mu
                if x%p==0: ok=False
            p+=1
        if ok: s+=mu*2**(n//d)
    return s//n
def fam():
    F={}
    for l in open('family.txt'):
        l=l.strip()
        if not l: continue
        i,rest=l.split(' ',1); name,co=rest.split('|')
        F[i]=(name,co.split())
    return F
def locC(i,D=14):
    L=[l for l in open('loc/%s.txt'%i)]
    return float(L[D-1].split('C_cum=')[1])
def load(path):
    R=collections.defaultdict(lambda: collections.defaultdict(lambda:[0,0,0]))
    for l in open(path):
        p=l.split()
        if p[0]!='C': continue
        m,cl,N,s,ir,e=map(int,p[1:])
        a=R[m][(cl,N)]; a[0]+=s;a[1]+=ir;a[2]+=e
    return R
def naive(i,m,cellmap,C):
    tot=0
    for (cl,N),v in cellmap.items(): pass
    return None
