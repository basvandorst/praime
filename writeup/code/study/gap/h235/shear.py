"""h235 P1: the integer shear acts trivially (exact integer arithmetic).

(x,y) -> (x, y - n x) is in SL_2(Z) and fixes every column.  On the hyperbola column x the vertex
summand depends on alpha_x = {Y/x}; after the shear the relevant quantity is {(Y - n x^2)/x}.
Claim: (Y - n x^2) mod x == Y mod x for every integer n, so the shear does no work.
Second clause: {x beta'_x} == alpha_x, i.e. ((Y mod x^2) mod x) == Y mod x  (section 257).
"""
import json
import random

random.seed(20261227)
N = 100000
fail_shear = 0
fail_jet = 0
examples = []
for _ in range(N):
    e = random.choice([8, 9, 10, 11, 12])
    Y = random.randrange(10**e, 2 * 10**e)
    X = int((Y ** 0.5) / 2)
    x = random.randrange(X + 1, 2 * X + 1)
    n = random.randrange(-1000, 1001)
    if (Y - n * x * x) % x != Y % x:
        fail_shear += 1
        if len(examples) < 5:
            examples.append(("shear", Y, x, n))
    if (Y % (x * x)) % x != Y % x:
        fail_jet += 1
        if len(examples) < 5:
            examples.append(("jet", Y, x, n))

out = {"n_trials": N, "fail_shear": fail_shear, "fail_jet": fail_jet, "examples": examples}
print(json.dumps(out))
json.dump(out, open("shear.json", "w"), indent=1)
