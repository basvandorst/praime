import cmath, math
from chars import Lzeros, torsion
for M in map(int,open('moduli.txt').read().split()):
    D,G,ix,mul,ords,chars,val,out=Lzeros(M)
    if len(ords)>1: continue
    N=ords[0]; Z={ch[0]:[a for a in al if abs(abs(a)-2**.5)<1e-8] for ch,al in out}
    hit=tot=0; orders=set()
    for j in range(1,N):
        for a in Z[j]:
            tot+=1
            for b in Z[(2*j)%N]:
                t=torsion(b/a,Mmax=8*N,tol=1e-8)
                if t: hit+=1; orders.add(t); break
    print(M,'deg',D,'N',N,'zeros with Frobenius-torsion partner',hit,'/',tot,'orders',sorted(orders)[:8])
