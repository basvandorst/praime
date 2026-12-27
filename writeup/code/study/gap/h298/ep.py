from fractions import Fraction as F
# exponent pair processes (Graham-Kolesnik)
def A(pq):
    p,q=pq; return (p/(2*p+2), (p+q+1)/(2*p+2))
def B(pq):
    p,q=pq; return (q-F(1,2), p+F(1,2))
def adm(pq):
    p,q=pq; return 0<=p<=F(1,2) and F(1,2)<=q<=1 and p<=q
start=(F(0),F(1))
seen={start}; frontier=[start]
for depth in range(9):
    new=[]
    for pq in frontier:
        for g in (A,B):
            try: r=g(pq)
            except Exception: continue
            if adm(r) and r not in seen:
                seen.add(r); new.append(r)
    frontier=new
# our sum: y=Y^{1/3}, M=Y^{1/6} -> bound Y^{(2p+q)/6}; trivial Y^{1/6}
best=sorted(seen,key=lambda pq:2*pq[0]+pq[1])
print("closure size:",len(seen))
print("%-22s %-10s %-12s %s"%("pair","2p+q","beats triv?","delta = (1-(2p+q))/6"))
for pq in best[:6]:
    s=2*pq[0]+pq[1]
    print("%-22s %-10s %-12s %s"%("(%s,%s)"%pq, s, s<1, (1-s)/6 if s<1 else "-"))
print()
named={'trivial':(F(0),F(1)),'2nd-deriv (1/2,1/2)':(F(1,2),F(1,2)),
       'Weyl (1/6,2/3)':(F(1,6),F(2,3)),'AAB (1/14,11/14)':(F(1,14),F(11,14)),
       'Bombieri-Iwaniec (9/56,37/56)':(F(9,56),F(37,56)),
       'Huxley (32/205,269/410)':(F(32,205),F(269,410)),
       'Bourgain (13/84,55/84)':(F(13,84),F(55,84))}
print("%-32s %-10s %-11s %-14s %s"%("pair","2p+q","in closure","bound exp","delta"))
for nm,pq in named.items():
    s=2*pq[0]+pq[1]
    print("%-32s %-10s %-11s %-14s %s"%(nm,s,pq in seen,F(s,6),(1-s)/6 if s<1 else "WORSE than trivial"))
print()
print("conjecture (eps,1/2+eps) -> 2p+q -> 1/2, delta ->", (1-F(1,2))/6)
print("check convention: (1/2,1/2) bound exponent =",F(2*F(1,2)+F(1,2),6),"= 1/4 ?",F(2*F(1,2)+F(1,2),6)==F(1,4))
print("AAB via processes:",A(A(B(start)))," == (1/14,11/14)?",A(A(B(start)))==(F(1,14),F(11,14)))
