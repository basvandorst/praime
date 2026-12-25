# Closed-form sieve ladder of the smooth own term own_sm^(z) from the 10c local factors.
# Smooth = core of |n - k| divides 210 (16 cores c, 2 signs s; class 1: all cores, m even; class 3: even cores, m odd).
# own_sm^(z) = (1/P) sum_{pairs} sgn_2 E_k[N N'] prod_q E_q^(z)(pair) - zeros_z,
#   N_{c,s}(k) = sum_m D(y_m), y_m = k + s c m^2 in the window; D = 4P/L_w (uniform; sieved integers) or 2/ln y (primes, z = inf);
#   E_q^(z) = 10c factor for q <= z (q | c cases at q = 3, 5, 7 only), unsieved factor 1 - (2q-1)/(q^2 (q+1)) for q > z (q never
#   divides a smooth core above 7); class 1: odd-even core pairs vanish ((2/k) averages to 0); class 3: sgn = s s'.
#   zeros_z = delta_z (J_sm/J) sum_{q > z} 1/(q(q+1)): sieved elements with gcd(n, k) > 1 (symbol 0) counted in J but not in S.
# Inputs: x_c, the window list, prime counts P (counts only).  No Legendre symbol of any prime is used.  argv: XC tag [Pfile]
import numpy as np, math, sys, json, os
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, odd_squarefree
from sympy import primerange, isprime
XC = int(sys.argv[1]); tag = sys.argv[2]
Pfile = sys.argv[3] if len(sys.argv) > 3 else f"/home/bas/praime/writeup/code/study/knots/z_zero/P_{tag}.json"
Pj = json.load(open(Pfile))
A = [0.1, 0.3, 0.5, 1.0, 2.0]; names = ["a%.1f" % a for a in A] + ["L"]; NW = 6
LEV = [7, 11, 13, 17, 19, 23, 31, 43, 59, 79, 113, 199, 499]
QMAX = 200000
spf = spf_sieve(int(1.06 * XC) + 2)
ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
CORES = [c for c in range(1, 211) if 210 % c == 0]
QS = np.array(list(primerange(3, QMAX)), dtype=np.int64)
def leg(a, q):
    a %= q
    if a == 0: return 0
    return 1 if pow(int(a), (q - 1) // 2, q) == 1 else -1
# chi_q(d) for the 32 squarefree d = +-(divisor of 210), all q
chi = {}
for d0 in CORES:
    for sg in (1, -1):
        d = sg * d0
        chi[d] = np.array([leg(d, int(q)) for q in QS], dtype=np.float64)
def sqf_part(n):  # squarefree part of positive n (n = c c', c, c' | 210)
    r = 1
    for q in (2, 3, 5, 7):
        e = 0
        while n % q == 0: n //= q; e += 1
        if e % 2: r *= q
    return r
def Eq_profile(c, s, cp, sp, cls):
    """array over QS of the sieved (prime) local factor E_q, and the unsieved factor U_q (q > z)."""
    d = s * sp * c * cp; dsf = (1 if d > 0 else -1) * sqf_part(abs(d))
    E = 1 + (QS / (QS + 1.0)) * chi[dsf] / (QS - 1.0) ** 2
    U = 1 - (2 * QS - 1.0) / (QS ** 2 * (QS + 1.0))
    for i, q in enumerate((3, 5, 7)):
        p1 = q / (q + 1.0); sig = 1 if cls == 1 else leg(-1, q)
        dc, dcp = c % q == 0, cp % q == 0
        if dc and dcp: E[i] = p1 * (q / (q - 1.0)) ** 2
        elif dc: E[i] = -sig * p1 * q * leg(-sp * cp, q) / (q - 1.0) ** 2
        elif dcp: E[i] = -sig * p1 * q * leg(-s * c, q) / (q - 1.0) ** 2
        else: pass  # generic formula above
        U[i] = E[i]  # q <= 7 is always sieved
    return E, U
zeros_tail = {z: float(sum(1.0 / (q * (q + 1.0)) for q in primerange(z + 1, 10 ** 6))) + 1.0 / 10 ** 6 for z in LEV}
def counts(k, c, s, x1, x2, cls, prime):
    """per k (array): N_{c,s}(k) = sum over m of the right parity with x1 <= k + s c m^2 < x2 of D(y)."""
    k = k.astype(np.float64)
    if s > 0: lo = np.maximum(0.0, (x1 - k) / c); hi = (x2 - k) / c          # m^2 in [lo, hi)
    else: lo = np.maximum(0.0, (k - x2) / c); hi = (k - x1) / c              # m^2 in (lo, hi]
    r = 0 if cls == 1 else 1   # m even in class 1, odd in class 3
    if not prime:
        if s > 0: ma = np.ceil(np.sqrt(lo)); mb = np.ceil(np.sqrt(hi)) - 1
        else: ma = np.floor(np.sqrt(lo)) + 1; mb = np.floor(np.sqrt(hi))
        ma = np.maximum(ma, 1)
        # count m = r mod 2 in [ma, mb]
        n = np.floor((mb - r) / 2) - np.ceil((ma - r) / 2) + 1
        return np.maximum(n, 0)
    # prime profile: weighted sum 2/ln y, in chunks
    out = np.zeros(len(k)); mmax = int(math.sqrt(hi.max())) + 2
    ms = np.arange(r if r else 2, mmax + 1, 2, dtype=np.float64)
    for i0 in range(0, len(k), 400):
        kk = k[i0:i0 + 400, None]; y = kk + s * c * ms[None, :] ** 2
        ok = (y >= x1[i0:i0 + 400, None]) & (y < x2[i0:i0 + 400, None]) & (y > 1)
        out[i0:i0 + 400] = np.where(ok, 2.0 / np.log(np.where(ok, y, 3.0)), 0.0).sum(1)
    return out
def bounds_arr(ks, w):
    if w == NW - 1: return np.zeros(len(ks)), 4.0 * ks
    a = A[w]; return np.ceil(ks * (1 - a / 2)), np.ceil(ks * (1 + a / 2))
out = {}
for cls in (1, 3):
    ks = ks_all[ks_all % 4 == cls]; nk = len(ks)
    cores = CORES if cls == 1 else [c for c in CORES if c % 2 == 0]
    fams = [(c, s) for c in cores for s in (1, -1)]; NF = len(fams)
    # local-factor profiles per pair
    prof = {}
    for i, (c, s) in enumerate(fams):
        for j, (cp, sp) in enumerate(fams):
            if j < i: continue
            w2 = 1.0
            if cls == 1 and (c % 2) != (cp % 2): w2 = 0.0
            sgn = 1.0 if cls == 1 else float(s * sp)
            E, U = Eq_profile(c, s, cp, sp, cls)
            prof[(i, j)] = (sgn * w2, E, U)
    for w, name in enumerate(names):
        P = Pj[f"{name}|{cls}"]["P"]
        res = {"P": P, "levels": LEV + ["inf"], "own_sm": [], "own_sm_nozero": [], "zeros": [], "Jsm_over_J": None}
        x1, x2 = bounds_arr(ks, w); Lw = (x2 - x1)
        for prime in (False, True):
            Nmat = np.zeros((NF, nk))
            for i, (c, s) in enumerate(fams):
                n = np.zeros(nk)
                for i0 in range(0, nk, 2000):  # window bounds differ per k
                    sl = slice(i0, i0 + 2000)
                    n[sl] = counts(ks[sl], c, s, x1[sl], x2[sl], cls, prime)
                Nmat[i] = n if prime else n * (4 * P / Lw)
            M = Nmat @ Nmat.T / nk   # E_k[N N']
            if not prime: Jsm_over_J = float((Nmat.sum(0) / (4 * P / Lw)).mean() / (Lw.mean() / 4))
            levels = ["inf"] if prime else LEV
            for z in levels:
                tot = 0.0
                for (i, j), (wgt, E, U) in prof.items():
                    if wgt == 0: continue
                    if z == "inf": fac = float(np.prod(E))
                    else: fac = float(np.prod(np.where(QS <= z, E, U)))
                    mult = 1.0 if i == j else 2.0
                    tot += mult * wgt * M[i, j] * fac
                val = tot / P
                if z == "inf": res["own_sm_inf"] = val
                else:
                    Jz = (Lw.mean() / 4) * float(np.prod([(1 - 1.0 / q) for q in primerange(3, z + 1)]))
                    dz = P / Jz; zc = dz * Jsm_over_J * zeros_tail[z]
                    res["own_sm_nozero"].append(val); res["zeros"].append(zc); res["own_sm"].append(val - zc)
        res["Jsm_over_J"] = Jsm_over_J
        out[f"{name}|{cls}"] = res
        print(f"{name:5s}{cls} own_sm(z): " + " ".join(f"{v:.4f}" for v in res["own_sm"]) + f" | inf {res['own_sm_inf']:.4f}  (zeros_7 {res['zeros'][0]:.4f}, Jsm/J {Jsm_over_J:.3f})", flush=True)
json.dump(out, open(f"form_{tag}.json", "w"), indent=1)
