"""The bulk-repair family interpolates: M=1 is the whole sawtooth sum, M>=x0 the divisors."""
import math, random, json
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from bulk import piece, split
rnd = random.Random(5)
rows=[]
for Y in (10**8, 10**10, rnd.randrange(10**10, 2*10**10)):
    A = math.isqrt(Y)
    for _ in range(4):
        x0 = rnd.randrange(A, 2*A); l, D, r = piece(Y, x0)
        sm, sp = split(r, D, 1)
        S1 = sorted(set(sm)|set(sp))
        Psi = sum(Fraction(v, D) - Fraction(1,2) for v in r)
        R1  = sum(Fraction(r[t], D) - Fraction(1,2) for t in S1)
        # top end: M = D (tolerance 1/D) keeps only r=0 and r=D-... i.e. exact points
        smD, spD = split(r, D, D)
        exact = [t for t,v in enumerate(r) if v == 0]
        rows.append(dict(Y=Y, x0=x0, l=l, nS1=len(S1), whole=(len(S1)==l),
                         R1_eq_Psi=(R1==Psi), nexact=len(exact),
                         topS=len(set(smD)|set(spD)), top_is_exact=(sorted(set(smD)|set(spD))==exact)))
print("M=1: S is all of [0,l) and R(S)=Psi    :",
      sum(1 for d in rows if d['whole'] and d['R1_eq_Psi']), "/", len(rows))
print("M=D: S is exactly the integer points   :",
      sum(1 for d in rows if d['top_is_exact']), "/", len(rows))
print("exact-integer points per piece:", [d['nexact'] for d in rows])
json.dump(rows, open('collapse.json','w'))
