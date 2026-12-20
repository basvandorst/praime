from sympy import primerange
P=[0]+list(primerange(2,60_000))
M=3000
import math
r=[math.log(P[k])/k for k in range(1,len(P))]  # log of P[k]^(1/k)
r=[None]+r
x=[None]+[math.exp(t) for t in r[1:]]
fails={'c1':0,'c2':0,'c3':0,'c4':0,'s2':0,'s4':0,'ishikawa':0,'pnm_lt_pn^m':0}
for n in range(1,M+1):
    for m in range(1,M+1):
        if n*m<len(P):
            if not x[n]*x[m]>x[n*m]: fails['c1']+=1
            if not x[n]+x[m]>x[n*m]: fails['c2']+=1
            if not x[n]+x[m]>1+x[n*m]: fails['s2']+=1
            if n>=2 and m>=2 and not P[n]**m>P[n*m]: fails['pnm_lt_pn^m']+=1
        if n+m<len(P):
            if not x[n]*x[m]>x[n+m]: fails['c3']+=1
            if not x[n]+x[m]>x[n+m]: fails['c4']+=1
            if not x[n]+x[m]>1+x[n+m]: fails['s4']+=1
            if not P[n+m]<P[n]*P[m]: fails['ishikawa']+=1
print(len(P)-1,"primes; n,m<=",M,"failures:",fails)
print("max P[k]^(1/k) for k>=2:",max(x[2:]), "P[k]<2^k all k<=",len(P)-1,":",all(P[k]<2**k for k in range(2,len(P))))
