"""P2: the exchange a -> -abar mod q is an involution and q is invariant."""
from math import gcd
import json
fail = 0; trials = 0
for q in range(1, 201):
    for a in range(1, q+1):
        if gcd(a, q) != 1: continue
        trials += 1
        step1 = (-pow(a, -1, q)) % q if q > 1 else 0
        step2 = (-pow(step1, -1, q)) % q if q > 1 else 0
        if q == 1:
            if step2 != 0: fail += 1
        elif step2 % q != a % q:
            fail += 1
            if fail < 5: print("FAIL", a, q, step1, step2)
print(f"P2: trials={trials} failures={fail}")
# order of the map a -> -abar in the group of units, per q: must divide 2
orders = {}
for q in range(3, 61):
    for a in range(1, q):
        if gcd(a,q)!=1: continue
        x=a; o=0
        while True:
            x=(-pow(x,-1,q))%q; o+=1
            if x==a%q: break
        orders.setdefault(q, set()).add(o)
print("distinct orbit lengths over q=3..60:", sorted(set().union(*orders.values())))
json.dump({"trials":trials,"failures":fail,"orbit_lengths":sorted(set().union(*orders.values()))}, open("invol.json","w"), indent=1)
