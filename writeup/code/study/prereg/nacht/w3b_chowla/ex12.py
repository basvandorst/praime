from lib import *
for n in range(8,23):
    C=load('C',n);M=1<<n
    V=[];s=0
    for k in range(0,n+1):
        if k==0: s=C[0]
        else:
            for h in range(1<<(k-1),1<<k): s+=C[h]
        V.append(s/2**(n-1))
    print(n,' '.join(f'{v:.3f}' for v in V))
