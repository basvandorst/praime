"""Held-out Y = 10^12, plus K = 1 + 2 sum_d E_beta r(d), plus P7 (first piece)."""
import math, random, json, statistics as st

def V_statform(beta, n):
    s = float(n)
    for d in range(1, n):
        u = (d * beta) % 1.0
        s += 12.0 * (n - d) * (u * u - u + 1.0 / 6.0)
    return s

rng = random.Random(20261227)
Y = 10**12; X = math.isqrt(Y)
out = {}

betas = [Y / (x * x) for x in rng.sample(range(X + 1, 2 * X + 1), 3000)]
print("HELD OUT  Y = 1e12")
print(f"{'n':>6} {'median V/n':>12} {'mean V/n':>11} {'mean/median':>12}")
for n in (10, 100, 1000):
    vs = [V_statform(b, n) / n for b in betas]
    med = st.median(vs); mean = sum(vs) / len(vs)
    out[f"n{n}"] = dict(median=med, mean=mean, ratio=mean / med)
    print(f"{n:6d} {med:12.5f} {mean:11.5f} {mean/med:12.3f}")

print()
print("HELD OUT real window sums")
print(f"{'n':>6} {'#win':>6} {'median|S|':>11} {'sqrt(E S^2)':>12} {'R(n)':>8} {'Q':>8}")
for n in (10, 100, 1000):
    S = []; x = X + 1
    while x + n <= 2 * X and len(S) < 3000:
        s = 0.0
        for xx in range(x, x + n):
            s += (Y % xx) / xx - 0.5
        S.append(s); x += n
    medabs = st.median([abs(v) for v in S]); rms = math.sqrt(sum(v*v for v in S)/len(S))
    out[f"real_n{n}"] = dict(medabs=medabs, rms=rms, R=medabs/rms, Q=medabs/math.sqrt(n/12.0), nwin=len(S))
    print(f"{n:6d} {len(S):6d} {medabs:11.5f} {rms:12.5f} {medabs/rms:8.4f} {medabs/math.sqrt(n/12.0):8.4f}")

print()
print("K = 1 + 2 sum_{d=1}^{D} E_beta[r(d)]  (P3's constant)")
bs = [Y / (x * x) for x in rng.sample(range(X + 1, 2 * X + 1), 20000)]
run = 0.0
for D in (1, 10, 100, 1000, 5000):
    pass
Er = []
for d in range(1, 5001):
    acc = 0.0
    for b in bs:
        u = (d * b) % 1.0
        acc += 6.0 * (u * u - u + 1.0 / 6.0)
    Er.append(acc / len(bs))
for D in (1, 5, 10, 50, 100, 500, 1000, 5000):
    K = 1 + 2 * sum(Er[:D])
    print(f"  D = {D:>5}   K = {K:+.6f}")
out['K_5000'] = 1 + 2 * sum(Er[:5000])
out['Er1'] = Er[0]

print()
print("P7: the first piece's beta, against the band median")
X0 = X  # first piece of the band
b_first = Y / (X0 * X0)
for n in (10, 100, 1000):
    vf = V_statform(b_first, n) / n
    med = out[f"n{n}"]['median']
    print(f"  n = {n:>5}  V/n at first-piece beta = {vf:.5f}   band median {med:.5f}   ratio {vf/med:8.3f}")
    out[f"first_n{n}"] = dict(V_over_n=vf, ratio=vf / med)
json.dump(out, open('heldout.json', 'w'), indent=1)
