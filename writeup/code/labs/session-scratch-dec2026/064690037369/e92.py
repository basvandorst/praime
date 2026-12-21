import sys
L=10080
lam=[tuple(map(int,l.split())) for l in open('/home/bas/praime/writeup/data/p1279_primes.txt')]
FULL=(1<<L)-1
def cls_mask(a,m):
    x=0
    for n in range(a,L,m): x|=1<<n
    return x
def minimal_covers(k,s):
    used=[]
    for p,m in lam:
        a=[a for a in range(m) if (k*pow(2,a,p)+s)%p==0]
        if a: used.append((p,cls_mask(a[0],m)))
    covers=set()
    def rec(i,chosen,cov):
        if cov==FULL:
            for j in chosen:
                o=0
                for t in chosen:
                    if t!=j: o|=used[t][1]
                if o==FULL: return
            covers.add(tuple(sorted(used[j][0] for j in chosen))); return
        if len(chosen)>=20 or i==len(used): return
        if used[i][1]&~cov: rec(i+1,chosen+[i],cov|used[i][1])
        rest=cov
        for t in range(i+1,len(used)): rest|=used[t][1]
        if rest==FULL: rec(i+1,chosen,cov)
    rec(0,[],0)
    return sorted(covers,key=lambda c:(len(c),c))
for k,s in [(660664662814032650416080443,1),(3278650021,1),(141719191807,-1)]:
    c=minimal_covers(k,s); print(k,s,len(c))
    for x in c: print("  ",x)
