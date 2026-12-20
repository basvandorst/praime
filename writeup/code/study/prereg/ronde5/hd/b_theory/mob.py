from lf import *
def finv(a,P):
    e=deg(P); return powmod(a,(1<<e)-2,P)
def powmod(a,n,P):
    r=1
    while n:
        if n&1: r=mulmod(r,a,P)
        a=mulmod(a,a,P); n>>=1
    return r
def mob_from3(x,y,P):
    # find (a,b,c,d) with g(x_i)=y_i, using cross-ratio maps to (0,1,inf)
    def to01inf(z):
        z0,z1,z2=z
        # h(t)=(t-z0)(z1-z2)/((t-z2)(z1-z0)) as matrix [[A,B],[C,D]]
        A=z1^z2; B=mulmod(z0,z1^z2,P); C=z1^z0; D=mulmod(z2,z1^z0,P)
        return (A,B,C,D)
    def inv(M):
        A,B,C,D=M; return (D,B,C,A)
    def mul(M,N):
        a,b,c,d=M; e_,f,g,h=N
        return (mulmod(a,e_,P)^mulmod(b,g,P),mulmod(a,f,P)^mulmod(b,h,P),mulmod(c,e_,P)^mulmod(d,g,P),mulmod(c,f,P)^mulmod(d,h,P))
    return mul(inv(to01inf(y)),to01inf(x))
def apply(M,z,P):
    A,B,C,D=M
    num=mulmod(A,z,P)^B; den=mulmod(C,z,P)^D
    if den==0: return None
    return mulmod(num,finv(den,P),P)
def stabilizer(P):
    e=deg(P); roots=[]; x=2
    for s in range(e): roots.append(x); x=mulmod(x,x,P)
    idx={r:i for i,r in enumerate(roots)}
    out=[]
    for i in range(e):
        for j in range(e):
            if j==i: continue
            for k in range(e):
                if k in (i,j): continue
                M=mob_from3(roots[:3],[roots[i],roots[j],roots[k]],P)
                pi=[]
                for z in roots:
                    w=apply(M,z,P)
                    if w not in idx: pi=None; break
                    pi.append(idx[w])
                if pi: out.append((M,tuple(pi)))
    return out
