import time, sys
from itertools import combinations, permutations
from sympy import isprime
pairs=[(p,p+2) for p in range(3,700) if isprime(p) and isprime(p+2)]
def exists(vals,S):
    n=16
    lines=[]
    for c in combinations(range(n),4):
        if vals[c[0]]+vals[c[1]]+vals[c[2]]+vals[c[3]]==S:
            lines.append(sum(1<<i for i in c))
    full=(1<<n)-1
    def parts(cands,used,acc,out):
        if used==full: out.append(list(acc)); return
        low=(~used)&(used+1)
        for L in cands:
            if L&low and not (L&used):
                acc.append(L); parts(cands,used|L,acc,out); acc.pop()
    rows=[]; parts(lines,0,[],rows)
    perms=list(permutations(range(4)))
    for R in rows:
        cl=[L for L in lines if all(bin(L&r).count('1')==1 for r in R)]
        cols=[]; parts(cl,0,[],cols)
        for C in cols:
            v=[[vals[(R[i]&C[j]).bit_length()-1] for j in range(4)] for i in range(4)]
            F=[f for f in perms if sum(v[i][f[i]] for i in range(4))==S]
            for f in F:
                for g in F:
                    if any(f[i]==g[i] for i in range(4)): continue
                    finv={f[i]:i for i in range(4)}
                    h=[finv[g[i]] for i in range(4)]
                    if all(h[h[i]]==i for i in range(4)): return True
    return False
test=[(5,7),(29,31),(71,73),(149,151),(17,19),(41,43),(59,61),(137,139)]
vals=[x for pr in test for x in pr]
print("sanity Vantieghem 258:",exists(vals,258))
BOUND=int(sys.argv[1]) if len(sys.argv)>1 else 1028
sets=[]
for comb in combinations(range(len(pairs)),8):
    ps=[pairs[i] for i in comb]
    tot=sum(a+b for a,b in ps)
    if tot>BOUND: continue
    if tot%4: continue
    flat=[x for pr in ps for x in pr]
    if len(set(flat))<16: continue
    sets.append((tot//4,ps))
sets.sort()
print("candidate sets with 4S<=%d:"%BOUND,len(sets),"S range",sets[0][0],sets[-1][0])
t0=time.time(); hits=[]; done=0
for S,ps in sets:
    flat=[x for pr in ps for x in pr]
    if exists(flat,S): hits.append((S,ps)); print("HIT",S,ps,flush=True)
    done+=1
    if time.time()-t0>50: break
print("checked",done,"of",len(sets),"in %.1fs"%(time.time()-t0),"hits",len(hits))
