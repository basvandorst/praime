import itertools
from gf import *
def gl_pred(K,L,F,lamL):
    k=len(F)-1
    s=F[k-1] if k>=1 else 0
    return lamL[0]**(k+1)*lamL[s]
for r in (2,3):
    K=Field(r);q=K.q
    Ls=[]
    for d in (2,4):
        for c in itertools.product(range(q),repeat=d+1):
            L=list(c)
            if L[d]==0 or L[1]==0: continue
            if d==4 and L[3]==0 or d==2:
                Ls.append(L)
    if r==3: Ls=Ls[::23]
    kmax=3 if r==2 else 2
    tot=bad=0
    for L in Ls:
        lamL=[lam(K,padd(L,[a])) for a in range(q)]
        for k in range(0,kmax+1):
            for c in itertools.product(range(q),repeat=k):
                F=list(c)+[1]
                v=lam(K,compose(K,F,L))
                tot+=1
                if v!=gl_pred(K,L,F,lamL): bad+=1
    print(f"q={q} train GL_q: L count={len(Ls)} cases={tot} mismatches={bad}")
