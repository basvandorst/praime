import itertools
def sign(perm):
    n=len(perm);seen=[0]*n;s=1
    for i in range(n):
        if not seen[i]:
            j=i;l=0
            while not seen[j]: seen[j]=1;j=perm[j];l+=1
            if l%2==0: s=-s
    return s
for e in (2,3,4):
    n=1<<e;odd=0;tot=0
    gens=[]
    for i in range(e):
        for j in range(e):
            if i!=j: gens.append(('tv',i,j))
    for t in range(n):
        p=[x^t for x in range(n)];tot+=1;odd+=(sign(p)<0)
    for _,i,j in gens:
        p=[x^(((x>>j)&1)<<i) for x in range(n)];tot+=1;odd+=(sign(p)<0)
    print(f"e={e}: translations + elementary transvections checked={tot}, odd={odd}")
