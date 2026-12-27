import math, json
from fractions import Fraction as F
from sympy import integer_nthroot
rows=[]
for k in (8,10,12,14,18,30,100):
    Y=10**k; H,_=integer_nthroot(Y**9,28); L=math.log(Y)
    rows.append({"k":k,"H":H,"log2p":L*L,"H_over_log2":H/(L*L),
                 "margin_Y_1_84":10**(k/84)})
print("exponent margin: 1/3 - 9/28 =",F(1,3)-F(9,28),"  (=1/84, so the gain is Y^(1/84))")
print("%-5s %-14s %-10s %-9s %-10s"%("log10Y","H=Y^(9/28)","log^2 p","H/log^2p","Y^(1/84)"))
for r in rows:
    print("%-5d %-14d %-10.0f %-9.2f %-10.3f"%(r["k"],r["H"],r["log2p"],r["H_over_log2"],r["margin_Y_1_84"]))
json.dump(rows,open("derive.json","w"),indent=1)
print()
print("smallest rule-COMPLIANT query (factored interval entirely above p+G): y = p+H+G+1")
print("it asks: is there a prime in (p, p+H+G+1]?  Interval length ~H =", rows[0]["H"],
      "at 1e8, vs gap bound log^2 p =", round(rows[0]["log2p"]))
