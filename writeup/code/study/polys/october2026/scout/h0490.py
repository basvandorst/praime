from math import isqrt
sol=[]
for n in range(1,1200,2):
    for k in range(0,n+1):
        v=2**n-2**k+1
        r=isqrt(v)
        if r*r==v: sol.append((n,k,r))
print([s for s in sol if s[0]!=s[1]], "trivial k=n count",sum(1 for s in sol if s[0]==s[1]))
