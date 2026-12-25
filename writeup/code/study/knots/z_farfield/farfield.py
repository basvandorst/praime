# Far-field test of the thinning rule (KNOTS 10m) at 4x the referee's statistics.
# Cell [1300000, 1500000), x_c = 1.4e6. Bins 24..30 of the 1/6-octave grid (r in [4.0, 8.98)),
# 2500 odd squarefree moduli per bin and class (seed fixed), same moduli for prediction and measurement.
# usage: farfield.py cls stage   (cls = 1 | 3, stage = pred | meas)
import numpy as np, math, sys, json, time, gmpy2
cls, stage = int(sys.argv[1]), sys.argv[2]
X1, X2 = 1300000, 1500000; XC = 1.4e6; MPB = 2500; SEED = 20261225; Z = 31
edges = 0.25 * 2.0 ** (np.arange(0, 32) / 6.0); BINS = list(range(24, 31))
t0 = time.time()
kmax = int(edges[31] * XC) + 2
# squarefree odd moduli up to kmax
sqfree = np.ones(kmax + 1, dtype=bool)
lim = int(math.isqrt(kmax)) + 1
sm = np.ones(lim + 1, dtype=bool); sm[:2] = False
for i in range(2, int(math.isqrt(lim)) + 1):
    if sm[i]: sm[i*i::i] = False
for q in np.nonzero(sm)[0]: sqfree[q*q::q*q] = False
kall = np.arange(1, kmax + 1, 2, dtype=np.int64); kall = kall[sqfree[kall]]
rng = np.random.default_rng(SEED + cls)
kc = kall[kall % 4 == cls]; ks = []
for b in BINS:
    lo, hi = edges[b] * XC, edges[b + 1] * XC
    cand = kc[(kc >= lo) & (kc < hi)]
    ks.append(np.sort(rng.choice(cand, size=MPB, replace=False)))
# cell: n = 1 mod 4; spf > 31 and not square (reference); primes
n = np.arange(X1 + ((1 - X1) % 4), X2, 4, dtype=np.int64)
sieved = np.ones(len(n), dtype=bool); isp = np.ones(len(n), dtype=bool)
for q in np.nonzero(sm)[0]:
    q = int(q)
    if q == 2: continue
    hit = (n % q == 0)
    if q <= Z: sieved &= ~hit
    isp &= ~hit
rt = np.sqrt(n).round().astype(np.int64); nonsq = rt * rt != n
ref = n[sieved & nonsq]; pr = n[isp]
J, P = len(ref), len(pr); delta = P / J
print(f"[cls{cls} {stage}] J={J} P={P} delta={delta:.5f} setup {time.time()-t0:.0f}s", flush=True)
jac = np.frompyfunc(gmpy2.jacobi, 2, 1)
if stage == "pred":
    ref_obj = ref.astype(object); out = {"J": J, "P": P, "delta": delta, "bins": {}}
    for b, kk in zip(BINS, ks):
        Vk = np.empty(len(kk))
        for i, k in enumerate(kk):
            S = int(jac(ref_obj, int(k)).astype(np.int64).sum()); Vk[i] = delta * (S * S - J) / J
        out["bins"][b] = dict(ks=[int(x) for x in kk], Vk=Vk.tolist(), Vpred=float(Vk.mean()), se_k=float(Vk.std(ddof=1) / math.sqrt(len(kk))))
        print(f"[cls{cls} pred] bin{b} r=[{edges[b]:.3f},{edges[b+1]:.3f}) Vpred={Vk.mean():+.4f} se_k={Vk.std(ddof=1)/math.sqrt(len(kk)):.4f} t={time.time()-t0:.0f}s", flush=True)
    for name, bb in (("wide_A", [25, 26, 27]), ("wide_B", [28, 29, 30])):
        V = np.concatenate([out["bins"][b]["Vk"] for b in bb]); out[name] = dict(Vpred=float(V.mean()), se_k=float(V.std(ddof=1) / math.sqrt(len(V))))
        print(f"[cls{cls} pred] {name} Vpred={V.mean():+.4f} se_k={V.std(ddof=1)/math.sqrt(len(V)):.4f}", flush=True)
    json.dump(out, open(f"pred_c{cls}.json", "w"))
else:
    pred = json.load(open(f"pred_c{cls}.json")); G = 16
    pr_obj = pr.astype(object); grp = np.arange(P) % G; ng = np.bincount(grp, minlength=G).astype(float)
    out = {"bins": {}}; Gall = {}
    for b in BINS:
        kk = pred["bins"][str(b)]["ks"]; Gs = np.empty((len(kk), G))
        for i, k in enumerate(kk):
            c = jac(pr_obj, int(k)).astype(np.int64); Gs[i] = np.bincount(grp, weights=c, minlength=G)
        Gall[b] = Gs
    def stats(Gs):
        S = Gs.sum(1); V = float(((S * S - P) / P).mean())
        # delete-one-group jackknife over prime groups
        jk = []
        for g in range(G):
            Sg = S - Gs[:, g]; Pg = P - ng[g]; jk.append(((Sg * Sg - Pg) / Pg).mean())
        jk = np.array(jk); se = float(math.sqrt((G - 1) / G * ((jk - jk.mean()) ** 2).sum()))
        return V, se
    for b in BINS:
        V, se = stats(Gall[b]); out["bins"][b] = dict(Vmeas=V, se_jk=se)
        print(f"[cls{cls} meas] bin{b} Vmeas={V:+.4f} se_jk={se:.4f} t={time.time()-t0:.0f}s", flush=True)
    for name, bb in (("wide_A", [25, 26, 27]), ("wide_B", [28, 29, 30])):
        V, se = stats(np.concatenate([Gall[b] for b in bb])); out[name] = dict(Vmeas=V, se_jk=se)
        print(f"[cls{cls} meas] {name} Vmeas={V:+.4f} se_jk={se:.4f}", flush=True)
    json.dump(out, open(f"meas_c{cls}.json", "w"))
