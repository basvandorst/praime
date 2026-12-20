from lib import *
import sys
F=fam()
for i,(name,co) in F.items():
    C=locC(i); R=load('train/%s.txt'%i)
    print(i,name,'C=%.4f'%C)
    for m in sorted(R):
        cells=R[m]; Ns=collections.Counter()
        S=sum(v[0] for v in cells.values()); I=sum(v[1] for v in cells.values()); E=sum(v[2] for v in cells.values())
        Nset=sorted(set(N for (cl,N) in cells))
        N=Nset[-1]
        nv=C*2**m*pi2(N)/2**N
        print('  m=%2d N=%s sqf=%7d irr=%6d naive=%9.1f ratio=%6.3f epsmean=%+.4f'%(m,Nset,S,I,nv,I/nv if nv else 0,E/S if S else 0))
