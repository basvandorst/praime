# gapH145: gamma^(-1/3) * E_beta min_k (k^2 gamma + ||k beta||) at tiny gamma, with the minimiser restricted to
# convergent denominators (Lemma CF) -- Monte Carlo over beta; also a check of Lemma CF against brute force at gamma = 1e-4.
import numpy as np, json, sys, math
from fractions import Fraction
rng = np.random.default_rng(7)
def m_cf(beta, gamma, K0):
    # convergent denominators of beta up to K0 (plus the next one for safety)
    best = math.inf; x = beta; p0, q0, p1, q1 = 0, 1, 1, 0
    while True:
        a = int(math.floor(x)); p0, p1 = p1, a * p1 + p0; q0, q1 = q1, a * q1 + q0
        if q1 == 0: break
        d = abs(q1 * beta - p1)
        v = q1 * q1 * gamma + d
        if v < best: best = v
        if q1 > K0: break
        fr = x - a
        if fr < 1e-15: break
        x = 1 / fr
    return best
def m_brute(beta, gamma, K):
    k = np.arange(1, K + 1); w = np.mod(k * beta, 1.0)
    return float(np.min(k * k * gamma + np.minimum(w, 1 - w)))
# Lemma CF check
g = 1e-4; K0 = int(1.2 * g ** (-1 / 3)) + 2; mism = 0; maxd = 0
for b in rng.uniform(0, 1, 20000):
    a = m_cf(b, g, 4 * K0); c = m_brute(b, g, 4 * K0); maxd = max(maxd, abs(a - c)); mism += abs(a - c) > 1e-12
print("LemmaCF check gamma=1e-4: mismatches", mism, "maxdiff", maxd)
res = dict(lemma_check=dict(gamma=g, n=20000, mismatches=int(mism), maxdiff=maxd), runs=[])
for g, N in [(1e-9, 400000), (1e-12, 400000), (1e-15, 200000)]:
    K0 = int(1.2 * g ** (-1 / 3)) + 2
    vals = np.array([m_cf(b, g, 2 * K0) for b in rng.uniform(0, 1, N)]) * g ** (-1 / 3)
    r = dict(gamma=g, N=N, mean=float(vals.mean()), se=float(vals.std() / np.sqrt(N)), max=float(vals.max()))
    res["runs"].append(r); print(r, flush=True)
json.dump(res, open("cf_rho.json", "w"), indent=1)
