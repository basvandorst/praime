from nc import *
irr=[f for f in range(2,1<<9) if is_irred(f)]
out=[]
for d in range(3,8):
    for L in range(1<<d,1<<(d+1)):
        A=sqrtpoly(deriv(L))
        if deg(A)<1: continue
        A,R,R2=setup(L)
        data=[]
        for P in irr:
            v=vec(P,1,R2)
            if v is None: continue
            data.append(P)
        best=None
        for J in range(1,26,2):
            rows=[]
            for P in data:
                rows.append((vec(P,J,R2),(1-lam(compose(P,L)))//2))
            if solve(rows) is not None: best=J;break
        out.append((d,L,deg(A),deg(R),best,len(data)))
        print(f"d={d} L={L:b} A={A:b} degA={deg(A)} R={R:b} J={best} n={len(data)}",flush=True)
