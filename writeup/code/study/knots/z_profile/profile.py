# Zero-constant thinning prediction of the whole column-variance profile.
# Reference: integers n in the cell [X1, X2), n = 1 mod 4, spf(n) > 31, not a perfect square.  Primes: p = 1 mod 4 in the cell.
# Thinning: each reference element kept independently with probability delta = P/J  =>  V_pred(k) = delta * (S_ref(k)^2 - J)/J.
# usage: profile.py X1 X2 tag stage   (stage = pred | meas)
import numpy as np, math, sys, json, time, gmpy2
from sympy import primerange
X1, X2, tag, stage = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
XC = (X1 + X2) / 2.0; MPB = 4000; SEED = 20261225
edges = 0.25 * 2.0 ** (np.arange(0, 32) / 6.0)  # 31 bins of 1/6 octave, r in [0.25, 9]
NB = len(edges) - 1
rng = np.random.default_rng(SEED)
# spf sieve up to X2 for the reference, up to kmax for squarefree moduli
def spf_sieve(n):
    s = np.zeros(n + 1, dtype=np.int32)
    for q in range(2, int(n ** 0.5) + 1):
        if s[q] == 0:
            m = s[q*q::q]; m[m == 0] = q
    s[(s == 0)] = 0
    return s
kmax = int(edges[-1] * XC) + 2
t0 = time.time()
spfk = spf_sieve(kmax)                      # spf == 0 means prime (or 0/1)
# odd squarefree moduli: no q^2 | k.  mark via q^2 multiples
sqfree = np.ones(kmax + 1, dtype=bool)
for q in primerange(2, int(kmax ** 0.5) + 1): sqfree[q*q::q*q] = False
kall = np.arange(1, kmax + 1, 2, dtype=np.int64); kall = kall[sqfree[kall]]
ks = {}
for cls in (1, 3):
    kc = kall[kall % 4 == cls]; sel = []
    for b in range(NB):
        lo, hi = edges[b] * XC, edges[b + 1] * XC
        cand = kc[(kc >= lo) & (kc < hi)]
        sel.append(rng.choice(cand, size=min(MPB, len(cand)), replace=False) if len(cand) > MPB else cand)
    ks[cls] = sel
# reference set
n = np.arange(X1 | 1, X2, 2, dtype=np.int64); n = n[n % 4 == 1]
sp = spfk[n]; isprime = (sp == 0); sp = np.where(isprime, n, sp)
rt = np.sqrt(n).round().astype(np.int64); nonsq = rt * rt != n
ref = n[(sp > 31) & nonsq]
pr = n[isprime]
J, P = len(ref), len(pr); delta = P / J
print(f"[{tag}] cell [{X1},{X2}) J={J} P={P} delta={delta:.5f} setup {time.time()-t0:.0f}s", flush=True)
jac = np.frompyfunc(gmpy2.jacobi, 2, 1)
def colsum(elems_obj, k): return jac(elems_obj, int(k)).astype(np.int64)
if stage == "pred":
    ref_obj = ref.astype(object)
    out = {"X1": X1, "X2": X2, "J": J, "P": P, "delta": delta, "edges": edges.tolist(), "bins": {}}
    for cls in (1, 3):
        for b in range(NB):
            kk = ks[cls][b]; Vk = np.empty(len(kk))
            for i, k in enumerate(kk):
                S = colsum(ref_obj, k).sum(); Vk[i] = delta * (S * S - J) / J
            out["bins"][f"{cls}|{b}"] = dict(nk=len(kk), Vpred=float(Vk.mean()), se_k=float(Vk.std(ddof=1) / math.sqrt(len(kk))), ks=[int(x) for x in kk])
            print(f"[{tag} pred] cls{cls} bin{b} r=[{edges[b]:.3f},{edges[b+1]:.3f}) nk={len(kk)} Vpred={Vk.mean():+.4f}+-{Vk.std(ddof=1)/math.sqrt(len(kk)):.4f} t={time.time()-t0:.0f}s", flush=True)
    json.dump(out, open(f"pred_{tag}.json", "w"))
else:
    pred = json.load(open(f"pred_{tag}.json"))
    pr_obj = pr.astype(object); G = 16; grp = np.arange(P) % G; ng = np.bincount(grp, minlength=G).astype(float)
    W = rng.multinomial(G, np.ones(G) / G, size=200).astype(float)  # resample multiplicities per group
    out = {"bins": {}}
    for cls in (1, 3):
        for b in range(NB):
            kk = pred["bins"][f"{cls}|{b}"]["ks"]; nk = len(kk)
            Gs = np.empty((nk, G))
            for i, k in enumerate(kk):
                c = colsum(pr_obj, k); Gs[i] = np.bincount(grp, weights=c, minlength=G)
            S = Gs.sum(1); Vk = (S * S - P) / P; V = Vk.mean()
            Sw = Gs @ W.T; Pw = W @ ng; Vb = ((Sw * Sw - (W * W) @ ng) / Pw).mean(0)  # 200 resamples
            se_boot = float(Vb.std(ddof=1)); se_k = float(Vk.std(ddof=1) / math.sqrt(nk))
            out["bins"][f"{cls}|{b}"] = dict(nk=nk, Vmeas=float(V), se_boot=se_boot, se_k=se_k)
            print(f"[{tag} meas] cls{cls} bin{b} Vmeas={V:+.4f} se_boot={se_boot:.4f} se_k={se_k:.4f} t={time.time()-t0:.0f}s", flush=True)
    json.dump(out, open(f"meas_{tag}.json", "w"))
