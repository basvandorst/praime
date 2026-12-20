# Idee 6+10 van de gebruiker: R(n) = k1/((n+1)/2) (=1 bij priemen) en d = k1 - m1, voor ALLE oneven n <= N.
import math
from collections import Counter
N=100000
def first_collision(n):
    seen={}
    for k in range(1,n):
        r=k*k%n
        if r in seen: return k,seen[r]
        seen[r]=k
def factor(n):
    f=[];d=3
    while d*d<=n:
        while n%d==0: f.append(d); n//=d
        d+=2
    if n>1: f.append(n)
    return f
def balanced(n):
    best=None
    for u in range(1,math.isqrt(n)+1):
        if n%u==0:
            v=n//u
            if best is None or u+v<best[0]+best[1]: best=(u,v)
    return best   # (u,v) met u+v minimaal, u<=v  (u=1 alleen als n priem)
rows=[]
R_eq1_not_prime=[]; d_mismatch=[]; prime_d_not1=[]
for n in range(15,N+1,2):
    k1,m1=first_collision(n); d=k1-m1; R=2*k1/(n+1); fs=factor(n); isp=len(fs)==1
    # verwachting: k1 = (u+v)/2 van de meest gebalanceerde splitsing met u>1 (als die bestaat en (u+v)/2 < (n+1)/2), anders (n+1)/2
    cands=[(u+n//u) for u in range(3,math.isqrt(n)+1,2) if n%u==0]
    k_exp=min(cands)//2 if cands else (n+1)//2
    if k1!=k_exp: d_mismatch.append((n,k1,k_exp))
    if R==1 and not isp: R_eq1_not_prime.append(n)
    if isp and d!=1: prime_d_not1.append(n)
    rows.append((n,k1,m1,d,R,len(fs),isp))
print(f"oneven n in [15,{N}]: {len(rows)} getallen")
print("k1 = (u+v)/2 van de meest gebalanceerde splitsing (u>1) klopt voor alle n? afwijkingen:",d_mismatch[:10],"aantal",len(d_mismatch))
print("R = 1 maar n niet priem:",R_eq1_not_prime[:20],"aantal",len(R_eq1_not_prime))
print("priem maar d != 1:",prime_d_not1[:10],"aantal",len(prime_d_not1))
comp=[r for r in rows if not r[6]]
# d bij samengestelde n: is d altijd een deler van n? en de kleinste factor? 
d_div=sum(1 for r in comp if r[0]%r[3]==0); d_smallest=sum(1 for r in comp if r[3]==min(factor(r[0])))
d_prime=sum(1 for r in comp if len(factor(r[3]))==1 and r[3]>1)
print(f"samengesteld: {len(comp)}; d deelt n: {d_div} ({100*d_div/len(comp):.1f}%); d = kleinste priemfactor: {d_smallest} ({100*d_smallest/len(comp):.1f}%); d priem: {d_prime} ({100*d_prime/len(comp):.1f}%)")
semi=[r for r in comp if r[5]==2]
print(f"semipriemen pq (p<q): {len(semi)}; d = p: {sum(1 for r in semi if r[3]==min(factor(r[0])))} ; d = 1 (kwadraat p², 2p > (n+1)/2 alleen bij 9): {sum(1 for r in semi if r[3]==1)}")
# verdeling van R bij samengestelde getallen
Rs=sorted(r[4] for r in comp)
print(f"R bij samengestelde n: min {Rs[0]:.4f}, mediaan {Rs[len(Rs)//2]:.4f}, 90% {Rs[int(.9*len(Rs))]:.4f}, max {Rs[-1]:.4f}")
bins=Counter(min(int(r*10),9) for r in Rs)
print("histogram R (tienden):",[bins.get(i,0) for i in range(10)])
# R als functie van structuur: voor semipriem R = (p+q)/(pq+1)
print("voorbeelden: n, k1, m1, d, R, factoren")
for n in (15,21,39,55,57,77,105,9,25,49,121,225,315,1001,2*3*5*7*11+1 if False else 3003, 99991, 99999):
    k1,m1=first_collision(n); print(f"  {n:>6} {k1:>6} {m1:>6} {k1-m1:>5} {2*k1/(n+1):7.4f}  {factor(n)}")
