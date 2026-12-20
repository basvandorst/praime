#!/usr/bin/env python3
"""Verify a puzzle-1230 candidate: value = A*P(x)+c, P in binomial basis b (high->low), window x=0..N-1.
Checks primality, distinctness and that the decimal period of 1/p (= ord_p(10)) is even for every prime."""
import sys
from math import comb
sys.path.insert(0,'/tmp/prime'); from bin2poly import isprime, convert
def order10(p):
    n=p-1; f={}; m=n; q=2
    while q*q<=m:
        while m%q==0: f[q]=f.get(q,0)+1; m//=q
        q+=1
    if m>1: f[m]=f.get(m,0)+1
    o=n
    for q in f:
        while o%q==0 and pow(10,o//q,p)==1: o//=q
    return o
N=int(sys.argv[1]); A=int(sys.argv[2]); c=int(sys.argv[3]); b=[int(t) for t in sys.argv[4].split(',')]
bj=list(reversed(b)); vals=[A*sum(bj[j]*comb(x,j) for j in range(len(bj)))+c for x in range(N)]
ok=all(isprime(v) for v in vals); dist=len(set(abs(v) for v in vals))==N
per=[order10(abs(v)) for v in vals]
print("all prime:",ok,"distinct:",dist,"all periods even:",all(p%2==0 for p in per))
Q,m=convert(b); print("Q(x)*%d+%d with Q = ("%(A,c)+" ".join(f"{Q[k]:+d}x^{k}" for k in range(len(Q)-1,-1,-1))+f")/{m}")
print("values:",vals); print("periods:",per)
