import math, sympy
L=8
def S(t,Q=3000):
    s=1.0
    for q in sympy.primerange(2,Q):
        roots=[]
        for n in range(q):
            p=1
            for j in range(t): p=p*(n+j)%q
            if (p-1)%q==0: roots.append(n)
        bad=set((r-i)%q for r in roots for i in range(L))
        s*= (1-len(bad)/q)/(1-1/q)**L
        if s==0: return 0
    return s
for t in range(6,31):
    st=S(t)
    out=[]
    for X in (1e8,1e9,1e10):
        # expected count of runs n<=X: integral S*(1/(t ln n))^L dn approx
        e=st*X/(t*math.log(X))**L
        out.append("%.3g"%e)
    print(t,"%.3g"%st,out)
