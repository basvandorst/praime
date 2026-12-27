from fractions import Fraction as F
def A(pq):
    p,q=pq; return (p/(2*p+2),(p+q+1)/(2*p+2))
def B(pq):
    p,q=pq; return (q-F(1,2),p+F(1,2))
def adm(pq):
    p,q=pq; return 0<=p<=F(1,2) and F(1,2)<=q<=1 and p<=q
start=(F(0),F(1)); seen={start}; fr=[start]
for d in range(1,15):
    new=[]
    for pq in fr:
        for g in (A,B):
            r=g(pq)
            if adm(r) and r not in seen: seen.add(r); new.append(r)
    fr=new
    if not fr: break
    m=min(2*p+q for p,q in seen)
    print("depth %2d  |closure|=%-5d min(2p+q)=%-12s = %.6f   delta=%.6f"%(d,len(seen),m,float(m),float((1-m)/6)))
best=min(seen,key=lambda pq:2*pq[0]+pq[1])
print("\nbest:",best," 2p+q =",2*best[0]+best[1]," delta =",(1-(2*best[0]+best[1]))/6)
print("compare AAB (1/14,11/14): delta = 1/84 =",float(F(1,84)))
print("compare BI (9/56,37/56):  delta = 1/336 =",float(F(1,336)))
