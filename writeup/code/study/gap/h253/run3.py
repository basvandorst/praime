import json
from math import isqrt, gcd, factorial
from sympy import nextprime
from unit import Machine
p=999983
M=Machine(); g=M.next_gap(p); true=nextprime(p)-p
Mi=isqrt(p+g)
print("HELD OUT p=%d: gap=%d true=%d  ops=%d  maxbits=%d  M=%d  M^2+M+1=%d  L/M^2=%.4f"%(
    p,g,true,M.ops,M.maxbits,Mi,Mi*Mi+Mi+1,M.maxbits/Mi**2))
# P4 check on the law table
import json as j
rows=j.load(open('law.json'))
viol=[r for r in rows if r['N']>=100 and r['ops']*r['maxbits'] < 1000*r['N']**(1/3)]
print("P4 violations (N>=100):",len(viol))
for r in rows:
    if r['N'] in (128,512): print("  N=%d ops*bits=%.3e vs N^(1/3)=%.2f ratio=%.2e"%(
        r['N'],r['ops']*r['maxbits'],r['N']**(1/3),r['ops']*r['maxbits']/r['N']**(1/3)))
json.dump(dict(p=p,gap=g,true=true,ops=M.ops,maxbits=M.maxbits,M=Mi,law=Mi*Mi+Mi+1),open('heldout.json','w'),indent=1)
