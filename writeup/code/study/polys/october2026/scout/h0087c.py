import itertools, random, gmpy2
random.seed(1)
L1=[[0,1,2,3],[2,3,0,1],[3,2,1,0],[1,0,3,2]]
L2=[[0,1,2,3],[3,2,1,0],[1,0,3,2],[2,3,0,1]]
def sq(a,b,off=0): return [[a[L1[i][j]]+b[L2[i][j]]+off for j in range(4)] for i in range(4)]
def ok(M):
    v=[t for r in M for t in r]
    if len(set(v))!=16 or not all(gmpy2.is_prime(t) for t in v): return False
    L={sum(r) for r in M}|{sum(M[i][j] for i in range(4)) for j in range(4)}|{sum(M[i][i] for i in range(4)),sum(M[i][3-i] for i in range(4))}
    return len(L)==1
P=[p for p in range(3,400) if gmpy2.is_prime(p)]
grids=[]
for a in itertools.combinations(range(2,61,2),3):
    aa=(0,)+a
    Q=[p for p in P if all(gmpy2.is_prime(p+x) for x in aa)]
    for b in itertools.combinations(Q[:8],4):
        if ok(sq(aa,b)): grids.append((aa,b))
print("grids",len(grids))
grids.sort(key=lambda g:sum(g[0])+sum(g[1]))
best2=None
for g1,g2 in itertools.combinations(grids[:1500],2):
    a=[x+y for x,y in zip(g1[0],g2[0])]; b=[x+y for x,y in zip(g1[1],g2[1])]
    C=sq(a,b,1)
    if ok(C):
        s=sum(C[0])
        if best2 is None or s<best2[0]: best2=(s,sq(*g1),sq(*g2),C)
print("A+B+1:",best2)
best3=None
G=grids[:250]
for g1,g2,g3 in itertools.combinations(G,3):
    a=[x+y+z for x,y,z in zip(g1[0],g2[0],g3[0])]; b=[x+y+z for x,y,z in zip(g1[1],g2[1],g3[1])]
    C=sq(a,b)
    if ok(C):
        s=sum(C[0])
        if best3 is None or s<best3[0]: best3=(s,sq(*g1),sq(*g2),sq(*g3),C)
print("A+B+C:",best3)
