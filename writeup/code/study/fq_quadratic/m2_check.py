"""Loop 12: the full moduli space M_2 from the quintic and sextic families, against Petersen's theorem.

(1) E6_{a,b}(q) = sum over monic squarefree sextics r of Tr(Frob | V_{a,b}(y^2 = r)), from sextic_hist_q.npz.
(2) e_data(a,b) := (E6 + E5) / (q (q^2 - 1)) should be e_c(M_2, V_{a,b})(q): all squarefree binary sextic forms, (q-1) twists each,
    divided by |GL_2 x G_m / diagonal| = q (q-1)(q^2-1); V_{a,b} (a+b even) is twist-invariant.  Check: (a,b) = (0,0) gives q^3.
(3) e_c(A_2, V_{a,b}) by Petersen's theorem (Faber-van der Geer conjecture), level 1:
       -S[a-b, b+3] - s_{a+b+4} S[a-b+2] L^{b+1} + s_{a-b+2} - s_{a+b+4} L^{b+1} - S[a+3] + S[b+2] + (1 + (-1)^a)/2,
    S[2] = -L-1, s_2 = -1, S[j,k] genuine level-1 Siegel: zero for a+b <= 14 except S[0,10] (Saito-Kurokawa lift of weight 18, two
    conventions tried: 0 or S[18] + L^8 + L^9).
(4) e_c(A_{1,1}, V_{a,b}) by brute force: (1/2)[ sum over ordered pairs (E1,E2)/F_q of chi_{a,b}(a1 = -(t1+t2), a2 = t1 t2 + 2q)
                                                + sum over E/F_{q^2} of chi_{a,b}(a1 = 0, a2 = -t_{q^2}(E)) ],  weights 1/|Aut|
    (elliptic curves as monic squarefree cubics over F_q resp. F_{q^2}: sum_E F/|Aut| = sum_cubics F / (Q (Q-1)), Q the field size).
Test: e_data == e_Petersen(A_2) - e(A_{1,1}) for every (a,b) with a+b <= 14 and every prime q with a sextic histogram.
"""
import sys, glob, re, pickle, json, numpy as np, sympy as sp
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
sys.path.insert(0, D)
from genus2_fast import chi_tab, nonresidue
A1, A2, Q = sp.symbols('a1 a2 q')
polys = {k: sp.Poly(sp.sympify(v), A1, A2, Q) for k, v in pickle.load(open(D + 'sp4_chars.pkl', 'rb')).items()}
MAXS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 14
polys = {k: [(m, int(c)) for m, c in zip(P.monoms(), P.coeffs())] for k, P in polys.items() if k[0] + k[1] <= MAXS}
def chi(ab, x, y, q):
    return sum(c * x**i * y**j * q**k for (i, j, k), c in polys[ab])
E5 = json.load(open(D + 'genus2_local_E.json'))
pt = json.load(open(D + 'pari_traces.json')); dims = pt['dims']
def s(k):
    if k == 2: return -1
    if k < 2 or k % 2: return 0
    return int(dims[str(k)]['G1']) if str(k) in dims else 0
def S(k, q):
    if k == 2: return -q - 1
    if s(k) == 0: return 0
    return int(pt['traces'][str(k)]['G1'][str(q)])
import glob as _glob, re as _re
L1 = {}
for _fn in _glob.glob('/tmp/claude-1000/s/687288074341/scratchpad/dl_vdg/L1_j*_k*.json'):
    _j, _k = map(int, _re.findall(r'j(\d+)_k(\d+)', _fn)[0])
    try: _entries = json.load(open(_fn))
    except Exception: continue
    for _e in _entries:
        if int(_e.get('dimNonLift', 0)) > 0 and _e.get('traces'):
            d = L1.setdefault((_j, _k), {})
            for _t in _e['traces']: d[int(_t['q'])] = d.get(int(_t['q']), 0) + int(_t['value'])
def petersen(a, b, q, sk):
    v = -s(a + b + 4) * S(a - b + 2, q) * q**(b + 1) + s(a - b + 2) - s(a + b + 4) * q**(b + 1) - S(a + 3, q) + S(b + 2, q) + (1 if a % 2 == 0 else 0)
    if a == b and b % 2 == 1 and sk: v -= S(2 * b + 4, q) + s(2 * b + 4) * (q**(b + 1) + q**(b + 2))   # Saito-Kurokawa lifts in S[0, b+3], k = b+3 even: motive S[2k-2] + s_{2k-2}(L^{k-2} + L^{k-1})
    v -= L1.get((a - b, b + 3), {}).get(q, 0)                                       # genuine level-1 forms
    return v

def cubic_traces(q, Q2):
    """Return list of (t, weight) over monic squarefree cubics over F_Q (Q = q or q^2), t = Q + 1 - #E, weight = count (stack weight Q(Q-1) per curve)."""
    ch = chi_tab(q); nu = nonresidue(q)
    if not Q2:
        N = q**3; idx = np.arange(N); co = [idx % q, (idx // q) % q, (idx // q**2) % q]   # c0, c1, c2
        Sx = np.zeros(N, dtype=np.int64); disc_ok = np.ones(N, dtype=bool)
        # squarefree: no repeated root <-> gcd(f, f') = 1; count roots with multiplicity instead: repeated root iff some x has f(x) = f'(x) = 0
        for t in range(q):
            f = (((t + co[2]) * t + co[1]) * t + co[0]) % q
            fp = ((3 * t + 2 * co[2]) * t + co[1]) % q
            disc_ok &= ~((f == 0) & (fp == 0))
            Sx += ch[f]
        t = -Sx   # #E = q + 1 + sum chi(f(x)) ; t = q + 1 - #E = -sum chi
        return t[disc_ok], np.ones(disc_ok.sum(), dtype=np.int64)
    # over F_{q^2} = F_q(sqrt nu), elements (u, v) = u + v sqrt(nu); slice c2 = 0 if q != 3 (weight q^2), else all cubics
    Qf = q * q
    if q == 3:
        N = Qf**3; idx = np.arange(N); cs = [(idx // Qf**k) % Qf for k in range(3)]; w = 1
    else:
        N = Qf**2; idx = np.arange(N); cs = [(idx // Qf**k) % Qf for k in range(2)] + [np.zeros(N, dtype=np.int64)]; w = Qf
    cu = [c % q for c in cs]; cv = [c // q for c in cs]
    Sx = np.zeros(N, dtype=np.int64); ok = np.ones(N, dtype=bool)
    for xu in range(q):
        for xv in range(q):
            # f(x) = x^3 + c2 x^2 + c1 x + c0 ; Horner in F_{q^2}
            fu, fv = np.ones(N, dtype=np.int64), np.zeros(N, dtype=np.int64)
            for k in (2, 1, 0):
                fu, fv = (fu * xu + fv * xv * nu + cu[k]) % q, (fu * xv + fv * xu + cv[k]) % q
            # f'(x) = 3x^2 + 2 c2 x + c1
            gu, gv = np.full(N, 3 % q, dtype=np.int64), np.zeros(N, dtype=np.int64)
            gu, gv = (gu * xu + gv * xv * nu + 2 * cu[2]) % q, (gu * xv + gv * xu + 2 * cv[2]) % q
            gu, gv = (gu * xu + gv * xv * nu + cu[1]) % q, (gu * xv + gv * xu + cv[1]) % q
            ok &= ~(((fu == 0) & (fv == 0)) & ((gu == 0) & (gv == 0)))
            Sx += ch[(fu * fu - nu * fv * fv) % q]
    t = -Sx
    return t[ok], np.full(ok.sum(), w, dtype=np.int64)

def A11(q):
    t1, w1 = cubic_traces(q, False); t2, w2 = cubic_traces(q, True)
    assert w1.sum() == q**3 - q**2 and w2.sum() == q**6 - q**4, (w1.sum(), w2.sum())
    h1 = {}; h2 = {}
    for t, w in zip(t1, w1): h1[int(t)] = h1.get(int(t), 0) + int(w)
    for t, w in zip(t2, w2): h2[int(t)] = h2.get(int(t), 0) + int(w)
    out = {}
    for ab in polys:
        ordered = sum(c1 * c2 * chi(ab, -(u + v), u * v + 2 * q, q) for u, c1 in h1.items() for v, c2 in h1.items())
        conj = sum(c * chi(ab, 0, -t, q) for t, c in h2.items())
        num = sp.Rational(ordered, (q * (q - 1))**2) + sp.Rational(conj, q * q * (q * q - 1))
        out[ab] = num / 2
    return out

if __name__ == '__main__':
    hists = {}
    for fn in glob.glob(D + 'sextic_hist_*.npz'):
        q = int(re.search(r'_(\d+)\.npz', fn).group(1)); z = np.load(fn)
        hists[q] = [(int(x), int(y), int(w)) for x, y, w in zip(z['a1'], z['a2'], z['w'])]
    qs = sorted(hists); print('sextic primes:', qs, flush=True)
    E6 = {}; res = {0: {}, 1: {}}
    for q in qs:
        a11 = A11(q)
        for ab in sorted(polys, key=lambda t: (t[0] + t[1], t[1])):
            e6 = sum(w * chi(ab, x, y, q) for x, y, w in hists[q])
            E6.setdefault('%d,%d' % ab, {})[str(q)] = str(e6)
            e5 = int(E5['%d,%d' % ab][str(q)])
            edata = sp.Rational(e6 + e5, q * (q * q - 1))
            for sk in (0, 1):
                pred = petersen(*ab, q, sk) - a11[ab]
                res[sk].setdefault(ab, []).append((q, edata, pred, edata == pred))
        print('q = %d done; e_data(0,0) = %s (expect q^3 = %d); A11(0,0) = %s' % (q, res[0][(0, 0)][-1][1], q**3, a11[(0, 0)]), flush=True)
    json.dump(E6, open(D + 'sextic_local_E%s.json' % ('' if MAXS == 14 else MAXS), 'w'))
    for sk in (0, 1):
        print('\n=== S[0,10] convention:', 'SK lift S[18]+L^8+L^9' if sk else 'zero', '===')
        for ab in sorted(res[sk], key=lambda t: (t[0] + t[1], t[1])):
            rows = res[sk][ab]; ok = all(r[3] for r in rows)
            print('(%2d,%2d) %s' % (ab[0], ab[1], 'PASS all %d primes' % len(rows) if ok else 'FAIL  ' + '  '.join('q=%d data %s pred %s' % (r[0], r[1], r[2]) for r in rows if not r[3])[:300]))

# ---- closed form of e_c(A_{1,1}, V_{a,b}) (found 24 Dec 2026 from the brute force, a11_fit.log):
#   sum_{i>j} m_ij e1(i) e1(j) L^{(a+b-i-j)/2} + sum_i m_ii L^{(a+b)/2-i} (1/2)(e1(i)^2 + (-1)^b psi^2 e1(i)),
#   e1(i) = e_c(A_1, V_i) = -S[i+2] - 1 (i >= 2 even), L (i = 0), 0 (i odd); psi^2 = Frobenius at q^2 on the virtual motive,
#   psi^2 e1(i) = -(Tr T_{q^2}|S_{i+2} - s_{i+2} q^{i+1} + 1), psi^2 L = L^2.  (b even: Lambda^2 of the motive S[i+2]+1; b odd: Sym^2.)
import w1_theory as W
_tr2 = json.load(open(D + 'pari_tr2.json'))
def e1(i, q):
    if i == 0: return q
    if i % 2: return 0
    return -S(i + 2, q) - 1
def psi2_e1(i, q):
    if i == 0: return q * q
    if i % 2: return 0
    k = i + 2
    t = (int(_tr2[str(k)][str(q)]) - s(k) * q**(k - 1)) if s(k) > 0 else 0
    return -(t + 1)
def A11_closed(a, b, q):
    m = W.branching(a, b); v = 0
    for (i, j), c in m.items():
        e = (a + b - i - j) // 2
        if i > j: v += c * e1(i, q) * e1(j, q) * q**e
        elif i == j: v += c * sp.Rational(e1(i, q)**2 + (-1)**b * psi2_e1(i, q), 2) * q**e
    return v
