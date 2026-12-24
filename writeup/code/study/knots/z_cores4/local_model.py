# Local Hardy-Littlewood model of the Legendre column at k ~ p, to fourth order, by Monte Carlo over the symbols (k/q).
# Column (k = 1 mod 4): S(k) = sum_c (c/k) n_c(k), n_c(k) = sum_s N_c^s(k) prod_q F_q(c, s, (k/q)),
#   F_q = 1 - (-sc/q)(k/q)/(q-1)  (q not | c),  q/(q-1) (q | c, q not | k),  0 (q | c, q | k);  (c/k) = (2/k)^{v2(c)} prod_{q | c_odd} (k/q).
# N_c^s(k): PNT count of the shifts k + s c m^2 in the cell with the 2-adic restriction of the (k mod 8, p mod 8) class.
# Poisson counts given k: E[S^2 - P] = S_m^2, E[D4] = S_m^4, so V_C = E[S_m^2]/Pfull, R4_C = E[S_m^4]/Pfull^2 - 3V_C^2 (Pfull = class count).
# argv: x1 x2 tag kclass pclass [M]   kclass in 1,5,pool (k mod 8; pool = 1 mod 4 pooled); pclass in 1,5,all (p mod 8)
import numpy as np, math, sys, time, json
from sympy import primerange, factorint
x1, x2, tag, kcls, pcls = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
M = int(sys.argv[6]) if len(sys.argv) > 6 else 400000
QMAX = 3000; CMAX = 210
CB = [1, 2, 3, 5, 10, 20, 30, 50, 70, 100, 150, 210]
t0 = time.time()
xc = (x1 * x2) ** 0.5
QS = np.array([q for q in primerange(3, QMAX)]); nq = len(QS)
cores = [c for c in range(1, CMAX + 1) if all(e == 1 for e in factorint(c).values())]; NC = len(cores)
def leg(a, q):
    a %= q
    if a == 0: return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1
# a[c, s, q] = (-s c / q); indicator matrices over q for (c, s) columns
labels = [(c, s) for c in cores for s in (1, -1)]; NL = len(labels)
Ip = np.zeros((nq, NL)); Im = np.zeros((nq, NL)); Id = np.zeros((nq, NL)); Idodd = np.zeros((nq, NC))
for j, (c, s) in enumerate(labels):
    for i, q in enumerate(QS):
        q = int(q)
        if c % q == 0: Id[i, j] = 1
        else:
            a = leg(-s * c, q)
            if a == 1: Ip[i, j] = 1
            else: Im[i, j] = 1
for ci, c in enumerate(cores):
    for i, q in enumerate(QS):
        if c % int(q) == 0: Idodd[i, ci] = 1
v2 = np.array([1 if c % 2 == 0 else 0 for c in cores])
# PNT counts N_c^s on a grid of k positions in the band
NG = 64
kgrid = np.linspace(0.9 * xc, 1.1 * xc, NG)
mmax = int(math.sqrt(x2 - x1)) + 3
def allowed_m(c, kc, pc):
    m = np.arange(2, mmax, 2)
    if pc == "all": return m
    kc = int(kc)
    if int(pc) == kc: return m if c % 2 == 0 else m[m % 4 == 0]
    else: return m[m % 4 == 2] if c % 2 == 1 else m[:0]
def Ncounts(kc):
    Nbar = np.zeros((NG, NL))
    for j, (c, s) in enumerate(labels):
        m = allowed_m(c, kc, pcls)
        if len(m) == 0: continue
        y = kgrid[:, None] + s * c * m[None, :] ** 2
        ok = (y >= x1) & (y < x2)
        Nbar[:, j] = np.where(ok, 2 / np.log(np.where(ok, y, 3.0)), 0).sum(1)
    return Nbar
Nbar = {kc: Ncounts(kc) for kc in ((1, 5) if kcls == "pool" else (int(kcls),))}
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1])
Pfull = float(len(primes) if pcls == 'all' else (primes % 8 == int(pcls)).sum())
print('Pfull', Pfull)
print(tag, kcls, pcls, "NL", NL, "nq", nq, "setup", round(time.time() - t0), flush=True)
rng = np.random.default_rng(11)
qf = QS.astype(float)
p0 = 1 / (qf + 1)
NB = len(CB)
cbin = np.array([min(b for b in range(NB) if c <= CB[b]) for c in cores])
chunk = 25000; nch = M // chunk
accV = np.zeros((nch, NB)); accD = np.zeros((nch, NB)); accP = np.zeros((nch, NB)); accS2 = np.zeros((nch, NB))
for ch in range(nch):
    u = rng.random((chunk, nq))
    sig = np.where(u < p0, 0.0, np.where(u < p0 + (1 - p0) / 2, 1.0, -1.0))
    Lp = np.log1p(-sig / (qf - 1)); Lm = np.log1p(sig / (qf - 1)); Ld = np.where(sig != 0, np.log(qf / (qf - 1)), -60.0)
    logF = Lp @ Ip + Lm @ Im + Ld @ Id                       # (chunk, NL)
    if kcls == "pool": kc_arr = rng.choice([1, 5], chunk)
    else: kc_arr = np.full(chunk, int(kcls))
    gi = rng.integers(0, NG, chunk)
    Nb = np.zeros((chunk, NL))
    for kc in Nbar: Nb[kc_arr == kc] = Nbar[kc][gi[kc_arr == kc]]
    mu = Nb * np.exp(logF)                                    # (chunk, NL) per (c, s)
    mu_c = mu[:, 0::2] + mu[:, 1::2]                          # (chunk, NC)
    negc = (sig == -1).astype(float) @ Idodd; zero = ((sig == 0).astype(float) @ Idodd) > 0
    t = np.where(kc_arr == 1, 1.0, -1.0)[:, None]
    sym = np.where(zero, 0.0, (-1.0) ** negc) * np.where(v2[None, :] == 1, t, 1.0)
    term = sym * mu_c
    for b in range(NB):
        sel = cbin <= b
        S = term[:, sel].sum(1); P = mu_c[:, sel].sum(1)
        accV[ch, b] = np.mean(S ** 2 / Pfull); accD[ch, b] = np.mean(S ** 4 / Pfull ** 2); accP[ch, b] = np.mean(P); accS2[ch, b] = np.mean(S ** 2)
    if ch % 4 == 0: print("chunk", ch, round(time.time() - t0), flush=True)
out = {}
print("local model, class k=%s mod 8, p=%s mod 8: cores <= C: V, se | R4, se | P" % (kcls, pcls))
for b in range(NB):
    V = accV[:, b].mean(); D = accD[:, b].mean(); R4 = D - 3 * V * V
    seV = accV[:, b].std() / math.sqrt(nch)
    R4s = accD[:, b] - 3 * accV[:, b] ** 2; seR = R4s.std() / math.sqrt(nch)
    out["C<=%d" % CB[b]] = [float(V), float(seV), float(R4), float(seR), float(accP[:, b].mean())]
    print("  C<=%-4d  V %+8.4f %7.4f | R4 %+9.4f %8.4f | P %8.1f" % (CB[b], V, seV, R4, seR, accP[:, b].mean()))
json.dump(out, open("model_%s_k%s_p%s.json" % (tag, kcls, pcls), "w"))
print("done", round(time.time() - t0))
