import sys; sys.path.insert(0,'.')
from fqvar import irreducibles, jacobi, monics, pgcd, deriv, deg
q=3; n=7
irr=irreducibles(n,q); I=len(irr)
tot=0; cnt=0; W5=0
for h in monics(5,q):
    T=sum(jacobi(f,h,q) for f in irr); W5 += T*T - I
    if deg(pgcd(h,deriv(h,q),q))==0: tot += T*T; cnt+=1
print('q=3 n=7: sum over squarefree quintics of T_h^2 = %d (%d quintics); W_5 = %d (log value -46440)' % (tot,cnt,W5))
