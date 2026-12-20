from mpmath import mp, mpf, log10, floor
from sympy import n_order
mp.dps=40
def first_k(p,kmax=2*10**7):
    d=len(str(p)); m=10**d
    o=n_order(p,m) if p%2 and p%5 else None
    lo=log10(mpf(p)); hi=log10(mpf(p+1))
    a=lo-floor(lo); b=hi-floor(hi)
    lp=log10(mpf(p))
    if o is None:
        ks=[k for k in range(2,4*d+40) if pow(p,k,m)==p%m]
        step=None
    k=2
    if o: 
        k=1+o; step=o
    while k<=kmax:
        f=k*lp; f-=floor(f)
        if a<=f<b and pow(p,k,m)==p%m: return k
        if step: k+=step
        else:
            k+=1
    return None
for p in [2,3,5,7,11,13,43,251,7499]:
    print(p,first_k(p))
missing=[233,263,353,367,373,397,409,421,431,433,457,461,463,467,479,491,503,509,521,523,541]
res={}
for p in missing:
    k=first_k(p); res[p]=k; print(p,k,flush=True)
# exact check for the smallest found k
p,k=min(((p,k) for p,k in res.items() if k),key=lambda t:t[1])
s=str(p**k); print("exact:",p,k,"digits",len(s),s[:len(str(p))],"...",s[-len(str(p)):])
