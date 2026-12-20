from sympy import primerange
import math
pats={'A':[2*x for x in (0,13,31,54,60,4,6,40,45,63)],'B':[2*x for x in (0,18,23,57,59,3,9,32,50,63)],'C':[2*x for x in (0,27,36,61,73,1,21,48,52,75)]}
for k,P in pats.items():
    P=sorted(P); C=1.0
    for q in primerange(2,10**6):
        nu=len(set(p%q for p in P)); C*=(1-nu/q)/(1-1/q)**10
    for X in (1e12,1e13,1e14,1e15):
        L=math.log(X); cnt=C*X/L**10
        # interior composite prob approx: numbers coprime to 6 strictly inside, not in pattern
        inner=[y for y in range(1,P[-1]) if y not in P and math.gcd(y+0,6)==1]
        print(k,P,"C=%.3g"%C,"X=%g exp=%.3g"%(X,cnt))
