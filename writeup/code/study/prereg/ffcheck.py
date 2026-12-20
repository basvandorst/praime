import itertools,sys
def irreducible(f,q):  # f coeff list low->high monic; trial division by all monic of deg<=n/2
    n=len(f)-1
    for d in range(1,n//2+1):
        for g in itertools.product(range(q),repeat=d):
            g=list(g)+[1]; r=f[:]
            for i in range(n-d,-1,-1):
                c=r[i+d]
                if c:
                    for j in range(d+1): r[i+j]=(r[i+j]-c*g[j])%q
            if not any(r[:d]): return False
    return True
q,n,h=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
I=A=0
for c in itertools.product(range(q),repeat=n):
    f=list(c)+[1]
    if irreducible(f,q):
        I+=1; g=f[:]
        for j,ch in enumerate(h): g[j]=(g[j]+int(ch))%q
        A+=irreducible(g,q)
print(q,n,I,A)
