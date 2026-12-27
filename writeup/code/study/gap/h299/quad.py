"""P5: is section 337's QUADRATIC sequence the same object as the rotation?
   u_t = ((t^2 + c) mod x0)/x0 .  Section 337 used Y = x0^2 + 1, i.e. c = 1."""
import math, random, statistics as st, json
from sympy import nextprime

def windows_quad(x0, c, n, nwin, rng):
    """|S| over nwin windows of n consecutive t at random offsets."""
    S = []
    for _ in range(nwin):
        t0 = rng.randrange(1, x0)
        s = 0.0
        for t in range(t0, t0 + n):
            s += ((t * t + c) % x0) / x0 - 0.5
        S.append(s)
    return S

def windows_rot(beta, n, nwin, rng):
    S = []
    for _ in range(nwin):
        cc = rng.random()
        s = 0.0
        for h in range(n):
            s += (cc + h * beta) % 1.0 - 0.5
        S.append(s)
    return S

rng = random.Random(20261227)
out = {}
print("P5: QUADRATIC sequence (337's object)   R = median|S|/sqrt(E S^2); indep -> 0.6745")
print(f"{'x0':>12} {'kind':>7} {'n':>6} {'median|S|':>11} {'sqrt(ES^2)':>11} {'R':>8} {'Q':>8}")
for x0, kind in ((10**6, '10^k'), (nextprime(10**6), 'prime'), (10**7, '10^k'), (nextprime(10**7), 'prime')):
    x0 = int(x0)
    for n in (100, 1000):
        S = windows_quad(x0, 1, n, 400, rng)
        medabs = st.median([abs(v) for v in S]); rms = math.sqrt(sum(v*v for v in S)/len(S))
        Q = medabs / math.sqrt(n/12.0)
        out[f"q_{x0}_{n}"] = dict(R=medabs/rms, Q=Q)
        print(f"{x0:12d} {kind:>7} {n:6d} {medabs:11.5f} {rms:11.5f} {medabs/rms:8.4f} {Q:8.4f}")

print()
print("Control: the ROTATION at the same n, beta drawn from the band density")
for n in (100, 1000):
    S = []
    for _ in range(400):
        u = rng.random(); beta = (2 - u) ** -2          # inverse CDF of (1/2)b^{-3/2} on [1/4,1)
        S.extend(windows_rot(beta, n, 1, rng))
    medabs = st.median([abs(v) for v in S]); rms = math.sqrt(sum(v*v for v in S)/len(S))
    out[f"rot_{n}"] = dict(R=medabs/rms, Q=medabs/math.sqrt(n/12.0))
    print(f"{'--':>12} {'rot':>7} {n:6d} {medabs:11.5f} {rms:11.5f} {medabs/rms:8.4f} {medabs/math.sqrt(n/12.0):8.4f}")

print()
print("P7 restated: beta at the first piece of the band, for several Y")
for Y in (10**12, 10**12 + 7, 1112743072, 10**9, 999999999989):
    X = math.isqrt(Y)
    print(f"  Y = {Y:>14}  X = {X:>8}  beta_first = Y/X^2 = {Y/(X*X):.9f}")
json.dump(out, open('quad.json', 'w'), indent=1)
