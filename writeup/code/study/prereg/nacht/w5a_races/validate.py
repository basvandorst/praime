import json,sys
from mods import deg
ex=json.load(open(sys.argv[1])); ok=bad=0
for line in open(sys.argv[2]):
    p=line.split()
    if p[0]!='M': continue
    n=int(p[1]); M=p[2]; c=list(map(int,p[3:]))
    E=ex[M]; G=E['G']; pi=E['pi'].get(str(n))
    if pi is None: continue
    tot=sum(c[r] for r in G)
    for i,r in enumerate(G):
        if c[r]==pi[i]: ok+=1
        else: bad+=1; print('MISMATCH',M,n,r,c[r],pi[i])
print('ok',ok,'bad',bad)
