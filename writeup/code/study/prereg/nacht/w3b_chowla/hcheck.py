import json
from lib import load
H=json.load(open('hayes_train.json')); bad=0; tot=0
for n in range(8,23):
    C=load('C',n); 
    for m,d in H.items():
        m=int(m)
        if n<m+1: continue
        k=n-m; V=sum(C[h] for h in range(1<<k))
        tot+=1
        if V!=d[str(n)]: bad+=1; print('mismatch',n,m,V,d[str(n)])
print('checked',tot,'mismatches',bad)
