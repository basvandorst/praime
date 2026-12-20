import gmpy2
from sympy import Poly, symbols
def plan(n,SQ,maxS):
    for s in range(maxS,0,-1):
        num=9*n*(2*s+1)-6-n-SQ*s
        if num%7==0: return s,num//7
n=49081
s,M=plan(n,29,int(n/3.041393)+1)
while gmpy2.mpz(1100)**s>gmpy2.mpz(10)**n: s,M=plan(n,29,s-1)
print("R49081:",s,M,"digits",390636*s+1+n+M, 2*n<195317)
n=1031
# Heuer Q=10^75630+8*10^37815+1, exact coefficients of (t^2+8t+1)^s
best=None
p=[1]
coeffs={}
cur=[1]
for s in range(1,1200):
    nxt=[0]*(len(cur)+2)
    for i,c in enumerate(cur):
        nxt[i]+=c; nxt[i+1]+=8*c; nxt[i+2]+=c
    cur=nxt
    if max(cur)<=10**n and (9*n*(2*s+1)-6-n-10*s)%7==0: best=(s,(9*n*(2*s+1)-6-n-10*s)//7,min(cur))
print("Heuer:",best,"digits",75630*best[0]+1+n+best[1], 2*n<37815)
