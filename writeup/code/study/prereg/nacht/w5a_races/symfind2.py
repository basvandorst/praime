import json,sys
from symfind import candidates, phi
ex=json.load(open('exact30.json'))
for M in map(int,sys.argv[1:]):
    E=ex[str(M)]; G=E['G']
    base=json.load(open('syms_train.json'))[str(M)]
    for r in (2,3,4,5,6,10,15):
        for i in range(r):
            ns=[n for n in range(8,25) if n%r==i]
            S=[]
            for s,y in candidates(M,G):
                if [s,y] in base: continue
                good=True
                for n in ns:
                    pi=dict(zip(G,E['pi'][str(n)]))
                    if any(pi.get(phi(M,s,y,a,n))!=pi[a] for a in G): good=False;break
                if good: S.append((s,y))
            if S: print(M,'n%%%d==%d'%(r,i),ns,S[:6],len(S))
