import json,sys
ex=json.load(open(sys.argv[1])); A,B=int(sys.argv[2]),int(sys.argv[3])
def part(E,n):
    d={}
    for r,v in zip(E['G'],E['pi'][str(n)]): d.setdefault(v,[]).append(r)
    return frozenset(frozenset(p) for p in d.values() if len(p)>1)
res={}
for M in map(int,open('moduli.txt').read().split()):
    E=ex[str(M)]; P={n:part(E,n) for n in range(A,B+1)}
    found=None
    for p in range(1,(B-A)//2+1):
        if all(P[n]==P[n+p] for n in range(A,B+1-p)): found=p; break
    ntie=sum(sum(len(x)*(len(x)-1)//2 for x in P[n]) for n in P)
    res[M]=found
    print(M,len(E['G']),'period',found,'tied pairs in window',ntie)
