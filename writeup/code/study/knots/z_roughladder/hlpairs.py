# HL pair sums for the ROUGH families (all squarefree cores c of d = n - k, not only c | 210), two pair classes:
#   D: same-core pairs (c, s, m) x (c, s', m') (c != c' excluded),  split into smooth cores (c | 210) and rough cores;
#   C_q: coupled pairs (c0, s, m) x (q c0, s', m') for q in QC, split by c0 smooth (-> cross term X) / c0 rough (-> own_ro).
# k-averaged local factors (squarefree k, P(q | k) = 1/(q+1); a = q/(q^2-1), b = 1/(q+1), N2 = (1-1/q)^2), per prime q:
#   q | c and q | c':  (1-b) q^2/(q-1)^2 if sieved (q <= z or primes), (1-b) if not;
#   q | c only:        -sig (1-b) q^2 chi_q(-s'c')/(q-1)^3 * 1[q not | m']  if sieved,  0 if not (complete periods in k);
#   q not | cc':       q | m, q | m': (1-b)/N2 | (1-b);  one of them: (1-a-b)/N2 | (1-b);  neither: q | n-n': (1-a)/N2 | 1,
#                      else (1-2a)/N2 | 1.
#   sig = 1 (class 1) or (-1/q) (class 3); weights: class 1: 1 (cores of a pair always have equal parity here), class 3: s s'.
# Integer level z: value = (16 P / L_w^2) sum w prod h;  primes: value = (1/P) sum w p p' prod f, p = 2/ln y.
# These are the units of decomp.py's  P E[.]/J^2.   argv: XC cls level(7|31|113|499|prime) [windows...]
import numpy as np, math, sys, json, time
from sympy import primerange
XC = int(sys.argv[1]); CLS = int(sys.argv[2]); LEVARG = sys.argv[3]
PRIME = LEVARG == "prime"; Z = 10 ** 9 if PRIME else int(LEVARG)
WIN = sys.argv[4:] if len(sys.argv) > 4 else ["a0.3", "a1.0", "a2.0", "L"]
QC = [q for q in primerange(11, 200)]
top = 4 * int(1.05 * XC) + 20
spf = np.zeros(top + 1, dtype=np.int64)
for q in range(2, int(top ** 0.5) + 1):
    if spf[q] == 0:
        sel = np.arange(q * q, top + 1, q); z_ = spf[sel] == 0; spf[sel[z_]] = q
idx = np.nonzero(spf == 0)[0]; spf[idx] = idx; spf[0] = 1; spf[1] = 1
core = np.arange(top + 1, dtype=np.int64)
for q in range(2, int(top ** 0.5) + 1):
    q2 = q * q
    while True:
        mm = core % q2 == 0; mm[0] = False
        if not mm.any(): break
        core[mm] //= q2
core[0] = 0
PR = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
def issmooth(c):
    x = c.copy()
    for q in (2, 3, 5, 7):
        while True:
            d = (x % q == 0) & (x > 1)
            if not d.any(): break
            x[d] //= q
    return x == 1
def leg_vec(x, q):
    """Legendre symbol (x/q) for int64 arrays x, q (q odd prime), vectorised square-and-multiply."""
    x = x % q; e = (q - 1) // 2
    res = np.ones_like(q); base = x.copy(); ee = e.copy()
    for _ in range(25):
        act = ee > 0
        if not act.any(): break
        odd = act & (ee % 2 == 1)
        res[odd] = (res[odd] * base[odd]) % q[odd]
        base[act] = (base[act] * base[act]) % q[act]
        ee[act] //= 2
    out = np.where(x == 0, 0, np.where(res == 1, 1, -1))
    return out
QA = np.arange(top + 1, dtype=np.float64); QA[QA < 2] = 2
AA = QA / (QA * QA - 1); BB = 1 / (QA + 1); N2 = (1 - 1 / QA) ** 2
SV = QA <= Z
GEN = np.where(SV, (1 - 2 * AA) / N2, 1.0)
T_M0 = np.where(SV, (1 - AA - BB) / N2, 1 - BB) / GEN             # one m divisible, relative to generic
T_BOTH = np.where(SV, (1 - BB) / N2, 1 - BB) / GEN                 # both m divisible
T_SAME = np.where(SV, (1 - AA) / N2, 1.0) / GEN                    # same residue (q | n - n'), q not | m m' c c'
T_CB = np.where(SV, (1 - BB) * QA * QA / (QA - 1) ** 2, 1 - BB) / GEN   # q | c and q | c'
T_CP = np.where(SV, -(1 - BB) * QA * QA / (QA - 1) ** 3, 0.0) / GEN      # q | one core, times sig*chi*1[q not | m_other]
def base_generic():
    v = 1.0
    for q in primerange(11, min(Z, 3000) + 1):
        a = q / (q * q - 1.0); v *= (1 - 2 * a) / (1 - 1.0 / q) ** 2
    return v
BG = base_generic()
def strip(x, qs=(2, 3, 5, 7)):
    x = x.copy()
    for q in qs:
        while True:
            d = (x % q == 0) & (x > 1)
            if not d.any(): break
            x[d] //= q
    return x
def apply_primes(val, x, fn):
    """Multiply val by prod over distinct primes q | x (x already stripped of 2,3,5,7) of fn(q, idx) (fn returns factor array)."""
    x = x.copy()
    while True:
        act = np.nonzero(x > 1)[0]
        if len(act) == 0: break
        q = spf[x[act]]
        val[act] *= fn(q, act)
        xa = x[act] // q
        while True:
            d = xa % q == 0
            if not d.any(): break
            xa[d] //= q[d]
        x[act] = xa
    return val
def pair_values(c, s, m, y, c2, s2, m2, y2):
    """prod of local factors (all q) for arrays of pairs; includes weight W and, for primes, p p'."""
    n = len(c)
    sig_cls = CLS
    val = np.full(n, BG)
    if CLS == 3: val *= (s * s2).astype(np.float64)
    if PRIME: val *= (2.0 / np.log(y)) * (2.0 / np.log(y2))
    # q = 3, 5, 7 explicit
    for q in (3, 5, 7):
        a = q / (q * q - 1.0); b = 1.0 / (q + 1); n2 = (1 - 1.0 / q) ** 2
        sig = 1 if CLS == 1 else (1 if q % 4 == 1 else -1)
        dc = c % q == 0; dc2 = c2 % q == 0; md = m % q == 0; m2d = m2 % q == 0; sm = (y - y2) % q == 0
        qv = np.full(n, q, dtype=np.int64)
        chi2 = leg_vec(-s2 * c2, qv); chi1 = leg_vec(-s * c, qv)
        both = (1 - b) * q * q / (q - 1.0) ** 2
        cp = -sig * (1 - b) * q * q / (q - 1.0) ** 3
        gen = np.where(md & m2d, (1 - b) / n2, np.where(md | m2d, (1 - a - b) / n2, np.where(sm, (1 - a) / n2, (1 - 2 * a) / n2)))
        f = np.where(dc & dc2, both, np.where(dc, np.where(m2d, 0.0, cp * chi2), np.where(dc2, np.where(md, 0.0, cp * chi1), gen)))
        val *= f
    # q >= 11: cores
    g = np.gcd(c, c2); u = c // g; u2 = c2 // g
    gs = strip(g); us = strip(u); u2s = strip(u2)
    val = apply_primes(val, gs, lambda q, i: T_CB[q])
    def coupled(q, i, other_s, other_c, other_m):
        chi = leg_vec(-other_s[i] * other_c[i], q)
        sig = np.ones(len(q)) if CLS == 1 else np.where(q % 4 == 1, 1.0, -1.0)
        return np.where(other_m[i] % q == 0, 0.0, T_CP[q] * sig * chi)
    val = apply_primes(val, us, lambda q, i: coupled(q, i, s2, c2, m2))
    val = apply_primes(val, u2s, lambda q, i: coupled(q, i, s, c, m))
    # q >= 11 dividing m, m', both, n - n' (skip primes dividing c c')
    ms = strip(m); m2s = strip(m2); gm = strip(np.gcd(m, m2)); dy = strip(np.abs(y - y2))
    cc = c * c2
    notc = lambda q, i: (cc[i] % q != 0)
    val = apply_primes(val, ms, lambda q, i: np.where(notc(q, i), T_M0[q], 1.0))
    val = apply_primes(val, m2s, lambda q, i: np.where(notc(q, i), T_M0[q], 1.0))
    val = apply_primes(val, gm, lambda q, i: np.where(notc(q, i), T_BOTH[q] / T_M0[q] ** 2, 1.0))
    val = apply_primes(val, dy, lambda q, i: np.where(notc(q, i) & (m[i] % q != 0) & (m2[i] % q != 0), T_SAME[q], 1.0))
    return val
def elements(k, x1, x2):
    lo = x1 - k; hi = x2 - k
    r0 = 0 if CLS == 1 else 2
    start = lo + ((r0 - lo) % 4)
    d = np.arange(start, hi, 4, dtype=np.int64)
    d = d[d != 0]
    y = k + d
    rt = np.sqrt(y).round().astype(np.int64)
    keep = (y > 4) & (rt * rt != y)          # the references exclude perfect squares (their symbol is 1, not a local-factor average)
    d = d[keep]; y = y[keep]
    ad = np.abs(d); c = core[ad]; m = np.sqrt(ad // c).round().astype(np.int64)
    assert np.all(c * m * m == ad)
    s = np.sign(d).astype(np.int64)
    return c, s, m, y
def window(k, name):
    if name == "L": return 0, 4 * k
    a = float(name[1:]); return math.ceil(k * (1 - a / 2)), math.ceil(k * (1 + a / 2))
CH = 2_000_000
def same_core_sum(c, s, m, y, sm_flag):
    """sum over unordered same-core pairs (times 2) of pair_values, split smooth/rough cores."""
    order = np.argsort(c, kind="stable"); c = c[order]; s = s[order]; m = m[order]; y = y[order]; smf = sm_flag[order]
    n = len(c); tot_sm = 0.0; tot_ro = 0.0; npairs = 0
    # pairs (i, i+t) with equal core, t = 1, 2, ...
    t = 1
    buf = []
    while True:
        i = np.nonzero(c[:n - t] == c[t:])[0]
        if len(i) == 0: break
        buf.append((i, i + t)); t += 1
        if sum(len(b[0]) for b in buf) > CH or True:
            pass
    I = np.concatenate([b[0] for b in buf]); J = np.concatenate([b[1] for b in buf])
    for c0 in range(0, len(I), CH):
        ii = I[c0:c0 + CH]; jj = J[c0:c0 + CH]
        v = pair_values(c[ii], s[ii], m[ii], y[ii], c[jj], s[jj], m[jj], y[jj])
        smp = smf[ii]
        tot_sm += 2 * v[smp].sum(); tot_ro += 2 * v[~smp].sum(); npairs += len(ii)
    return tot_sm, tot_ro, npairs
def coupled_sum(c, s, m, y, sm_flag):
    """for each q in QC: 2 * sum over pairs (core c0, core q c0) of pair_values, split by c0 smooth / rough."""
    order = np.argsort(c, kind="stable"); c = c[order]; s = s[order]; m = m[order]; y = y[order]; smf = sm_flag[order]
    outX = []; outR = []
    for q in QC:
        hasq = np.nonzero(c % q == 0)[0]
        if len(hasq) == 0: outX.append(0.0); outR.append(0.0); continue
        c0 = c[hasq] // q
        lo = np.searchsorted(c, c0, side="left"); hi = np.searchsorted(c, c0, side="right")
        cnt = hi - lo; keep = cnt > 0
        hasq = hasq[keep]; lo = lo[keep]; cnt = cnt[keep]
        if len(hasq) == 0: outX.append(0.0); outR.append(0.0); continue
        I = np.repeat(hasq, cnt)
        J = np.repeat(lo - np.cumsum(np.concatenate([[0], cnt[:-1]])), cnt) + np.arange(cnt.sum())
        tx = 0.0; tr = 0.0
        for c0_ in range(0, len(I), CH):
            ii = I[c0_:c0_ + CH]; jj = J[c0_:c0_ + CH]
            v = pair_values(c[ii], s[ii], m[ii], y[ii], c[jj], s[jj], m[jj], y[jj])
            smp = smf[jj]
            tx += 2 * v[smp].sum(); tr += 2 * v[~smp].sum()
        outX.append(float(tx)); outR.append(float(tr))
    return outX, outR
out = {}
t0 = time.time()
import os
NKG = int(os.environ.get("NKG", "3"))
kgrid = [int(k) | 1 for k in ((0.96 * XC, 1.0 * XC, 1.04 * XC) if NKG == 3 else (1.0 * XC,))]
kgrid = [k if k % 4 == CLS else k + 2 for k in kgrid]
for name in WIN:
    acc = {"Dsm": [], "Dro": [], "CX": [], "CR": [], "P": [], "N": [], "npairs": []}
    for k in kgrid:
        x1, x2 = window(k, name)
        P = int(np.searchsorted(PR, x2) - np.searchsorted(PR, x1))
        c, s, m, y = elements(k, x1, x2)
        smf = issmooth(c)
        Lw = x2 - x1; Nint = Lw / 4.0
        norm = (P / Nint ** 2) if not PRIME else (1.0 / P)
        dsm, dro, npairs = same_core_sum(c, s, m, y, smf)
        cx, cr = coupled_sum(c, s, m, y, smf)
        acc["Dsm"].append(norm * dsm); acc["Dro"].append(norm * dro); acc["CX"].append((norm * np.array(cx)).tolist()); acc["CR"].append((norm * np.array(cr)).tolist())
        acc["P"].append(P); acc["N"].append(len(c)); acc["npairs"].append(npairs)
        print(f"  {name} k={k} P={P} N={len(c)} pairs={npairs} Dsm={norm*dsm:.4f} Dro={norm*dro:.4f} sumCX={norm*sum(cx):.4f} sumCR={norm*sum(cr):.4f} t={time.time()-t0:.0f}s", flush=True)
    out[name] = {"Dsm": float(np.mean(acc["Dsm"])), "Dro": float(np.mean(acc["Dro"])), "CX": np.mean(acc["CX"], axis=0).tolist(),
                 "CR": np.mean(acc["CR"], axis=0).tolist(), "QC": QC, "P": acc["P"], "N": acc["N"], "npairs": acc["npairs"], "kgrid": kgrid}
    print(f"{name} cls{CLS} level {LEVARG}: Dsm {out[name]['Dsm']:.4f} Dro {out[name]['Dro']:.4f} sum CX {sum(out[name]['CX']):.4f} sum CR {sum(out[name]['CR']):.4f}", flush=True)
json.dump(out, open(f"hl_{XC}_c{CLS}_{LEVARG}.json", "w"), indent=1)
print("done", round(time.time() - t0))
