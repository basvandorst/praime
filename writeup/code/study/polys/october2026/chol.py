#!/usr/bin/env python3
"""Exact Cholesky of the Gram matrix G_ij = sum_x w_x C(x,i) C(x,j), x=0..N-1, printed to 30 digits.
usage: chol.py N d wmode outfile"""
import sys
from fractions import Fraction
from math import comb
from decimal import Decimal, getcontext
getcontext().prec=50
N=int(sys.argv[1]); d=int(sys.argv[2]); wmode=sys.argv[3]; out=sys.argv[4]
def w(x):
    if wmode=='uniform': return Fraction(1)
    t=Fraction(2*x-(N-1),N); return 1/(1+8*t**6)
G=[[sum(w(x)*comb(x,i)*comb(x,j) for x in range(N)) for j in range(d+1)] for i in range(d+1)]
# exact LDL^T then R = sqrt(D) L^T in Decimal
k=d+1; L=[[Fraction(0)]*k for _ in range(k)]; D=[Fraction(0)]*k
for j in range(k):
    D[j]=G[j][j]-sum(L[j][m]**2*D[m] for m in range(j))
    L[j][j]=Fraction(1)
    for i in range(j+1,k):
        L[i][j]=(G[i][j]-sum(L[i][m]*L[j][m]*D[m] for m in range(j)))/D[j]
def dsqrt(fr): return (Decimal(fr.numerator)/Decimal(fr.denominator)).sqrt()
with open(out,'w') as f:
    for i in range(k):
        sd=dsqrt(D[i])
        row=[]
        for j in range(k):
            if j<i: row.append('0')
            else:
                v=sd*(Decimal(L[j][i].numerator)/Decimal(L[j][i].denominator))
                row.append(f"{v:.30E}")
        f.write(" ".join(row)+"\n")
print("ok",out)
