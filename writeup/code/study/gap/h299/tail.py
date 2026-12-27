"""P2/P3/P4: is V(beta,n) heavy-tailed in beta?  Mean linear, median sub-linear?
   Uses the REAL band beta_x = Y/x^2 for x in (X,2X], X = floor(sqrt Y)."""
import math, random, json, statistics as st

def V_statform(beta, n):
    """V = Var(S_n)/sigma^2 = n + 12 sum_{d<n} (n-d) B_2({d beta}).  Exact identity."""
    s = float(n)
    for d in range(1, n):
        u = (d * beta) % 1.0
        s += 12.0 * (n - d) * (u * u - u + 1.0 / 6.0)
    return s

def band_betas(Y, count, rng):
    X = math.isqrt(Y)
    xs = rng.sample(range(X + 1, 2 * X + 1), min(count, X))
    return [Y / (x * x) for x in xs], X

def real_window_sums(Y, n, maxw):
    """Actual sums of psi(alpha_x) over consecutive-x windows of length n, exact residues."""
    X = math.isqrt(Y)
    out = []
    x = X + 1
    while x + n <= 2 * X and len(out) < maxw:
        s = 0.0
        for xx in range(x, x + n):
            s += (Y % xx) / xx - 0.5
        out.append(s)
        x += n
    return out

rng = random.Random(20261227)
res = {}
print("P2 / P3: V(beta,n)/n over the real band beta   (independent terms give 1.000)")
print(f"{'Y':>8} {'n':>6} {'median V/n':>12} {'mean V/n':>11} {'mean/median':>12} {'p90 V/n':>10}")
for Y, lab in ((10**9, '1e9'), (10**10, '1e10')):
    betas, X = band_betas(Y, 3000, rng)
    for n in (10, 100, 1000):
        vs = [V_statform(b, n) / n for b in betas]
        med = st.median(vs); mean = sum(vs) / len(vs)
        p90 = sorted(vs)[int(0.9 * len(vs))]
        res[f"{lab}_n{n}"] = dict(median=med, mean=mean, p90=p90)
        print(f"{lab:>8} {n:6d} {med:12.5f} {mean:11.5f} {mean/med:12.3f} {p90:10.5f}")

print()
print("P4: heavy tail of the REAL window sums   median|S| / sqrt(E S^2)")
print("    (independent terms -> 0.6745 at every n)")
print(f"{'Y':>8} {'n':>6} {'#win':>6} {'median|S|':>11} {'sqrt(E S^2)':>12} {'R(n)':>8} {'Q=med/sqrt(n/12)':>18}")
for Y, lab in ((10**9, '1e9'), (10**10, '1e10')):
    for n in (10, 100, 1000):
        S = real_window_sums(Y, n, 3000)
        if not S: continue
        medabs = st.median([abs(s) for s in S])
        rms = math.sqrt(sum(s * s for s in S) / len(S))
        R = medabs / rms
        Q = medabs / math.sqrt(n / 12.0)
        res[f"real_{lab}_n{n}"] = dict(medabs=medabs, rms=rms, R=R, Q=Q, nwin=len(S))
        print(f"{lab:>8} {n:6d} {len(S):6d} {medabs:11.5f} {rms:12.5f} {R:8.4f} {Q:18.4f}")

json.dump(res, open('tail.json', 'w'), indent=1)
