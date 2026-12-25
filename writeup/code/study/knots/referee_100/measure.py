"""Referee 100: measurement side. Primes p = 1 mod 4 in [2400000, 2600000) on the
registered moduli (moduli.npz). V_meas(bin, cls) = E_k[(S_p(k)^2 - P)/P], s.e. by a
bootstrap over 16 random prime groups (200 resamples). Compares with pred.json."""
import numpy as np, gmpy2, json, time, math, hashlib
t0 = time.time()
X1, X2 = 2400000, 2600000
d = np.load("moduli.npz"); ks, kb, kc, S_ref = d["k"], d["bin"], d["cls"], d["S_ref"]
print("moduli sha:", hashlib.sha256(ks.tobytes()).hexdigest()[:16])
N = X2 - X1
n = np.arange(X1, X2, dtype=np.int64)
is_prime = np.ones(N, dtype=bool)
lim = int(math.isqrt(X2)) + 1
small = np.ones(lim + 1, dtype=bool); small[:2] = False
for i in range(2, int(math.isqrt(lim)) + 1):
    if small[i]: small[i*i::i] = False
for q in np.nonzero(small)[0]:
    is_prime[(-X1) % q::q] = False
pr = n[(n % 4 == 1) & is_prime]
P = len(pr)
# independent primality check of a sample
import sympy
assert all(sympy.isprime(int(p)) for p in pr[::200])
print("P =", P)
rng = np.random.default_rng(777)
grp = rng.integers(0, 16, size=P)
Pg = np.bincount(grp, minlength=16)
Jc = gmpy2.jacobi
pr_list = pr.tolist()
Sg = np.zeros((len(ks), 16), dtype=np.int64)
for i, k in enumerate(ks.tolist()):
    kk = gmpy2.mpz(k)
    sym = np.fromiter(map(Jc, pr_list, [kk]*P), dtype=np.int8, count=P)
    Sg[i] = np.bincount(grp, weights=sym, minlength=16)
    if i % 5000 == 0: print(i, round(time.time()-t0, 1), flush=True)
S = Sg.sum(1)
np.savez_compressed("meas.npz", k=ks, S_p=S, Sg=Sg, Pg=Pg)
pred = json.load(open("pred.json"))
stat = (S.astype(float)**2 - P) / P
B = 200
rows = []
for e in pred["bins"]:
    b, c = e["bin"], e["cls"]
    m = (kb == b) & (kc == c)
    V = stat[m].mean()
    boots = []
    for _ in range(B):
        cnt = np.bincount(rng.integers(0, 16, size=16), minlength=16)
        Sb = Sg[m] @ cnt; Pb = int(Pg @ cnt)
        boots.append(((Sb.astype(float)**2 - Pb) / Pb).mean())
    se_b = float(np.std(boots, ddof=1))
    se_k = stat[m].std(ddof=1) / math.sqrt(m.sum())
    se = max(se_b, se_k)
    pull = (V - e["V_pred"]) / e["err"]
    rows.append(dict(bin=b, cls=c, r_lo=e["r_lo"], r_hi=e["r_hi"], V_pred=e["V_pred"],
                     err=e["err"], V_meas=V, se_boot=se_b, se_k=se_k, pull=pull,
                     within=abs(V - e["V_pred"]) <= e["err"], V_ref_raw=float(((S_ref[m].astype(float)**2 - d["J"]) / d["J"]).mean())))
json.dump(rows, open("compare.json", "w"), indent=1)
for c in (1, 3):
    print(f"\nclass {c}:  bin   r_lo   r_hi    V_pred    err   V_meas   se_boot   se_k    pull  ok")
    rc = [r for r in rows if r["cls"] == c]
    for r in rc:
        print(f"  {r['bin']:3d} {r['r_lo']:6.3f} {r['r_hi']:6.3f} {r['V_pred']:+8.4f} {r['err']:6.4f} {r['V_meas']:+8.4f} {r['se_boot']:7.4f} {r['se_k']:7.4f} {r['pull']:+6.2f}  {'Y' if r['within'] else 'N'}")
    ok = sum(r["within"] for r in rc)
    chi2 = sum(((r["V_meas"] - r["V_pred"]) / max(r["se_boot"], r["se_k"]))**2 for r in rc)
    chi2e = sum(((r["V_meas"] - r["V_pred"]) / r["err"])**2 for r in rc)
    print(f"  within: {ok}/31  mean|pull| {np.mean([abs(r['pull']) for r in rc]):.3f}  chi2/dof (own s.e.) {chi2/31:.2f}  chi2/dof (reg. err) {chi2e/31:.3f}")
print("time", round(time.time()-t0, 1))
