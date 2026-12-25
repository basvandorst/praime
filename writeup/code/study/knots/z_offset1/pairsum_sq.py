# Closed-form own_sm from the Hardy-Littlewood pair conjecture for the smooth shift families (cores c | 210), exact pair structure:
#   own_sm^(z) = (16 P / L_w^2) sum_{e != e'} w_ij prod_q h_q^(z)(e, e')            (sieved integers at level z, uniform density)
#   own_sm^prime = (1/P) sum_{e != e'} w_ij p_e p_e' prod_q f_q(e, e'),  p = 2/ln y   (primes = 1 mod 4)
# e = (family i = (c, s), m) with n = k + s c m^2 in the window; k-averaged local factors with squarefree-k weights
# (P(k = 0 mod q) = 1/(q+1), each nonzero class q/(q^2-1)), normalised by (1-1/q)^2:
#   q not | cc':  generic (1-2a)/N2; q | m only (1-a-b)/N2; q | m and q | m' (1-b)/N2; q not | mm', q | n-n' (1-a)/N2
#                 [a = q/(q^2-1), b = 1/(q+1), N2 = (1-1/q)^2];  unsieved q > z: 1, 1-b, 1-b, 1
#   q | c, q | c': (1-b) q^2/(q-1)^2;   q | c only: -sigma_q (1-b) q^2 chi_q(-s'c')/(q-1)^3 * 1[q not | m']  (sigma = 1, or (-1/q) in class 3)
#   w_ij: class 1: 0 if exactly one core even, else 1; class 3: s s'.
# Geometry averaged over a grid of k in [0.95, 1.05] x_c.  Inputs: x_c, P (prime counts).  No Legendre symbol of a prime.
# argv: XC tag Pfile [levels...]
import numpy as np, math, sys, json, time
from sympy import primerange
XC = int(sys.argv[1]); tag = sys.argv[2]; Pfile = sys.argv[3]; NOSQ = int(sys.argv[4]); WSEL = sys.argv[5].split(",")
Pj = json.load(open(Pfile))
A = [0.1, 0.3, 0.5, 1.0, 2.0]; names = ["a%.1f" % a for a in A] + ["L"]
LEV = [int(z) for z in sys.argv[6:]] if len(sys.argv) > 6 else [31]
Q = 3000; QS = [q for q in primerange(11, Q)]
CORES = [c for c in range(1, 211) if 210 % c == 0]
top = 4 * int(1.05 * XC) + 20
spf = np.zeros(top + 1, dtype=np.int32)
for q in range(2, int(top ** 0.5) + 1):
    if spf[q] == 0:
        sel = np.arange(q * q, top + 1, q); z_ = spf[sel] == 0; spf[sel[z_]] = q
idx = np.nonzero(spf == 0)[0]; spf[idx] = idx; spf[0] = 1; spf[1] = 1
def leg(a, q):
    a %= q
    if a == 0: return 0
    return 1 if pow(int(a), (q - 1) // 2, q) == 1 else -1
# ratio tables indexed by prime q (>= 11) for each level: value/generic
def tables(z):
    qa = np.arange(top + 1, dtype=np.float64); qa[qa < 2] = 2
    a = qa / (qa * qa - 1); b = 1 / (qa + 1)
    sv = qa <= z
    m0 = np.where(sv, (1 - a - b) / (1 - 2 * a), 1 - b)
    both = np.where(sv, (1 - b) / (1 - 2 * a), 1 - b)
    same = np.where(sv, (1 - a) / (1 - 2 * a), 1.0)
    return m0, both / m0 ** 2, same
def base_generic(z):
    """prod over q >= 11 of the generic factor (sieved for q <= z, 1 above)."""
    v = 1.0
    for q in QS:
        if q <= z:
            a = q / (q * q - 1.0); v *= (1 - 2 * a) / (1 - 1.0 / q) ** 2
    return v
def small_factor(q, c, s, cp, sp, cls, m_div, mp_div):
    """factor at q in {3,5,7} for the pair; m_div, mp_div: boolean arrays (q | m), (q | m')."""
    b = 1.0 / (q + 1); a = q / (q * q - 1.0); N2 = (1 - 1.0 / q) ** 2; sig = 1 if cls == 1 else leg(-1, q)
    dc, dcp = c % q == 0, cp % q == 0
    if dc and dcp: return np.full(len(m_div), (1 - b) * q * q / (q - 1.0) ** 2)
    if dc: return np.where(mp_div, 0.0, -sig * (1 - b) * q * q * leg(-sp * cp, q) / (q - 1.0) ** 3)
    if dcp: return np.where(m_div, 0.0, -sig * (1 - b) * q * q * leg(-s * c, q) / (q - 1.0) ** 3)
    return None  # generic treatment below
SQCOUNT = [0, 0]
def elements(k, cls, x1, x2, prime, rho):
    # rho: dict residue mod 8 -> density ratio (count of set elements in that class / half the total)
    fam, mm, yy, pp = [], [], [], []
    cores = CORES if cls == 1 else [c for c in CORES if c % 2 == 0]
    for ci, c in enumerate(cores):
        for s in (1, -1):
            mmax = int(math.sqrt(max(x2 - k, k - x1) / c)) + 2
            ms = np.arange(2 if cls == 1 else 1, mmax + 1, 2, dtype=np.int64)
            y = k + s * c * ms * ms; ok = (y >= x1) & (y < x2) & (y > 4)
            ms = ms[ok]; y = y[ok]
            if NOSQ:
                r_ = np.sqrt(y).round().astype(np.int64); nsq = r_ * r_ != y
                SQCOUNT[0] += int((~nsq).sum()); ms = ms[nsq]; y = y[nsq]
            SQCOUNT[1] += len(ms)
            fam.append(np.full(len(ms), 2 * ci + (0 if s > 0 else 1))); mm.append(ms); yy.append(y)
            pp.append(2.0 / np.log(y) if prime else np.ones(len(ms)))
    return np.concatenate(fam), np.concatenate(mm), np.concatenate(yy), np.concatenate(pp), cores
def pair_sum(k, cls, x1, x2, prime, z, rho):
    fam, mm, yy, pp, cores = elements(k, cls, x1, x2, prime, rho)
    NF = 2 * len(cores); NE = len(fam)
    fams = [(c, s) for c in cores for s in (1, -1)]
    # generic base per (i, j) over q >= 11, and the w weight
    bg = base_generic(z if not prime else 10 ** 9)
    W = np.zeros((NF, NF))
    for i, (c, s) in enumerate(fams):
        for j, (cp, sp) in enumerate(fams):
            if cls == 1: W[i, j] = 0.0 if (c % 2) != (cp % 2) else 1.0
            else: W[i, j] = s * sp
    t_m0, t_both, t_same = tables(z if not prime else 10 ** 9)
    SM = {}
    for q in (3, 5, 7):
        mode = np.zeros((NF, NF), dtype=np.int64); const = np.zeros((NF, NF))
        b = 1.0 / (q + 1); sig = 1 if cls == 1 else leg(-1, q)
        for i, (c, s) in enumerate(fams):
            for j, (cp, sp) in enumerate(fams):
                dc, dcp = c % q == 0, cp % q == 0
                if dc and dcp: mode[i, j] = 1; const[i, j] = (1 - b) * q * q / (q - 1.0) ** 2
                elif dc: mode[i, j] = 2; const[i, j] = -sig * (1 - b) * q * q * leg(-sp * cp, q) / (q - 1.0) ** 3
                elif dcp: mode[i, j] = 3; const[i, j] = -sig * (1 - b) * q * q * leg(-s * c, q) / (q - 1.0) ** 3
        SM[q] = (mode, const)
    iu = np.triu_indices(NE, 1)
    tot = 0.0; CH = 3_000_000
    for c0 in range(0, len(iu[0]), CH):
        ei = iu[0][c0:c0 + CH]; ej = iu[1][c0:c0 + CH]
        fi = fam[ei]; fj = fam[ej]; m = mm[ei]; mp = mm[ej]; y = yy[ei]; yp = yy[ej]
        wv = W[fi, fj]
        if cls == 1:
            ci = np.array([fams[f][0] for f in range(NF)]); oi = (ci[fi] % 2 == 1); oj = (ci[fj] % 2 == 1)
            oe = oi != oj
            modd = np.where(oi, m, mp)
            wv = np.where(oe, (rho[1] - rho[5]) * (modd % 4 == 0), wv)
        val = wv * pp[ei] * pp[ej] * bg
        # q = 3, 5, 7 (table-driven: mode 0 generic, 1 constant, 2 const unless q | m', 3 const unless q | m)
        for q in (3, 5, 7):
            md = (m % q == 0); mpd = (mp % q == 0); sm = ((y - yp) % q == 0)
            a = q / (q * q - 1.0); b = 1.0 / (q + 1); N2 = (1 - 1.0 / q) ** 2
            gen = np.where(md & mpd, (1 - b) / N2, np.where(md | mpd, (1 - a - b) / N2, np.where(sm, (1 - a) / N2, (1 - 2 * a) / N2)))
            mode, const = SM[q]
            mo = mode[fi, fj]; co = const[fi, fj]
            f = np.where(mo == 0, gen, np.where(mo == 1, co, np.where(mo == 2, np.where(mpd, 0.0, co), np.where(md, 0.0, co))))
            val *= f
        # q >= 11: corrections for primes dividing m, m', gcd, and n - n' (q not | m m')
        for arr, tab, is_same in ((m.copy(), t_m0, False), (mp.copy(), t_m0, False), (np.gcd(m, mp), t_both, False), (np.abs(y - yp), t_same, True)):
            x = arr.copy()
            # strip 2, 3, 5, 7
            for q in (2, 3, 5, 7):
                while True:
                    d = (x % q == 0) & (x > 1)
                    if not d.any(): break
                    x[d] //= q
            while True:
                act = x > 1
                if not act.any(): break
                q = spf[x[act]].astype(np.int64)
                r = tab[q]
                if is_same:
                    r = np.where((m[act] % q == 0) | (mp[act] % q == 0), 1.0, r)
                val[act] *= r
                xa = x[act] // q
                while True:
                    d = xa % q == 0
                    if not d.any(): break
                    xa[d] //= q[d]
                x[act] = xa
        tot += 2.0 * val.sum()
    Lw = x2 - x1
    return tot, NE, Lw
PR = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
PR1 = PR[PR % 8 == 1]; PR5 = PR[PR % 8 == 5]
def rho_prime(x1, x2):
    n1 = np.searchsorted(PR1, x2) - np.searchsorted(PR1, x1); n5 = np.searchsorted(PR5, x2) - np.searchsorted(PR5, x1)
    return {1: 2.0 * n1 / (n1 + n5), 5: 2.0 * n5 / (n1 + n5), 3: 1.0, 7: 1.0}
def rho_int(x1, x2, z):
    # reference: n = 1 mod 4, spf(n) > z, non-square; squares removed are odd squares s^2 (s odd, spf(s) > z), all = 1 mod 8
    J = (x2 - x1) / 4.0
    for q in primerange(3, z + 1): J *= (1 - 1.0 / q)
    s = np.arange(int(math.sqrt(max(x1, 1))) | 1, int(math.sqrt(x2)) + 2, 2)
    s = s[(s * s >= x1) & (s * s < x2) & (s > 1)]
    for q in primerange(3, z + 1): s = s[s % q != 0]
    S = len(s); J1 = J / 2 - S; J5 = J / 2
    return {1: 2.0 * J1 / (J1 + J5), 5: 2.0 * J5 / (J1 + J5), 3: 1.0, 7: 1.0}
out = {}
kgrid = [int(k) | 1 for k in np.linspace(0.95 * XC, 1.05 * XC, 5)]
t0 = time.time()
for cls in (1, 3):
    kg = [k if k % 4 == cls else k + 2 for k in kgrid]
    for w, name in enumerate(names):
        if name not in WSEL: continue
        P = Pj[f"{name}|{cls}"]["P"]
        res = {"P": P, "levels": LEV}
        vals = {z: [] for z in LEV}; vp = []
        for k in kg:
            if name == "L": x1, x2 = 0, 4 * k
            else: x1, x2 = math.ceil(k * (1 - A[w] / 2)), math.ceil(k * (1 + A[w] / 2))
            for z in LEV:
                tot, NE, Lw = pair_sum(k, cls, x1, x2, False, z, rho_int(x1, x2, z))
                vals[z].append(16 * P / Lw ** 2 * tot)
            tot, NE, Lw = pair_sum(k, cls, x1, x2, True, None, rho_prime(x1, x2))
            vp.append(tot / P)
        res["sq"] = list(SQCOUNT); SQCOUNT[0] = 0; SQCOUNT[1] = 0
        res["own_sm"] = [float(np.mean(vals[z])) for z in LEV]; res["own_sm_prime"] = float(np.mean(vp)); res["NE"] = int(NE)
        out[f"{name}|{cls}"] = res
        print(f"{name:5s}{cls} own_sm levels {LEV}: " + " ".join(f"{v:.4f}" for v in res["own_sm"]) + f" | prime {res['own_sm_prime']:.4f}  (NE {NE}, t={time.time()-t0:.0f}s)", flush=True)
json.dump(out, open(f"pairsum_{tag}.json", "w"), indent=1)
print({k: v["sq"] for k, v in out.items()})
