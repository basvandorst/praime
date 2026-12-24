"""Closed form of H_7(q) = sum_h (s_7 - s_1)^2 from the closed forms of the E_{a,b}.
Step 1: decompose (s_7 - s_1)^2 (a polynomial in a1, a2, q via Newton) as sum_{a+b <= 14} c_{ab}(q) Tr V_{a,b}(a1, a2, q), c_{ab} in Q[q]
        (exact linear algebra: the Tr V_{a,b} with a+b <= 14, a+b even, are a basis of the Sp(4)-invariant polynomials of degree <= 14 in the
        eigenvalues; we solve by matching coefficients of monomials a1^i a2^j q^k).
Step 2: E_{a,b}(q) closed = q(q-1) [Eis - product(Tate-twisted) + endo + lifts + T_{a,b}], T_{a,b} = -Siegel s[5,1] trace (a > b) or the a = b term.  Verified against the data for every (a,b) and every prime first.
Step 3: H_7 = sum c_{ab}(q) E_{a,b}(q); printed as polynomial part + form parts; checked against the direct H_7 values (h5_fit.py machinery).
"""
import sys, json, glob, re, pickle
import sympy as sp
from sympy import Rational, symbols, Poly, expand, factor
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
from rule_test import endo_motive
import glob, re as _re
sieg = {}   # (j, k) -> {q: sum of traces of genuine level-2 forms with character s[6] or s[5,1]}
for _fn in glob.glob('/tmp/claude-1000/s/687288074341/scratchpad/dl_vdg/L2_j*_k*.json'):
    _j, _k = map(int, _re.findall(r'j(\d+)_k(\d+)', _fn)[0])
    try: _entries = json.load(open(_fn))
    except Exception: continue
    for _e in _entries:
        if int(_e.get('dimNonLift', 0)) > 0 and _e.get('traces') and _e['character'].replace(' ', '') in ('6', '5,1'):
            d = sieg.setdefault((_j, _k), {})
            for _t in _e['traces']: d[int(_t['q'])] = d.get(int(_t['q']), 0) + int(_t['value'])
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
A1, A2, Q = symbols('a1 a2 q')
polys = {k: sp.sympify(v) for k, v in pickle.load(open(D + 'sp4_chars.pkl', 'rb')).items()}
qs = W.qs
N_ARG = int([a for a in sys.argv[1:] if a.isdigit()][0]) if any(a.isdigit() for a in sys.argv[1:]) else 7
MAXS = 2 * N_ARG

# ---- Step 2 first: closed forms and verification
def SIEG(j, k, q): return sieg.get((j, k), {}).get(q, 0)
def T_closed(a, b, q):
    """Remainder of the twisted dictionary (24 Dec 2026, clean_twist.log): zero for a > b >= 1 apart from the genuine level-2 Siegel
    form with character s[5,1] (coefficient -1); for a = b: -1 + c_b (L^{b+1} + L^{b+2}), c_b = 0 (b <= 2), 1 (3 <= b <= 6), 2 (b = 7)."""
    # (b = 0: the Siegel term applies too; the first S_5-invariant genuine form at (a, 3) is at a = 26)
    v = -SIEG(a - b, b + 3, q)
    if a == b:
        c = {0: 0, 1: 0, 2: 0, 3: 1, 4: 1, 5: 1, 6: 1, 7: 2, 8: 1, 9: 2, 10: 2, 11: 3, 12: 2, 13: 3}[b]   # empirical (clean_twist.log, fit22.log)
        v += -1 + c * (q**(b + 1) + q**(b + 2))
    return v
def E_closed(a, b, q):
    m = W.branching(a, b)
    if (a, b) == (0, 0): return q * (q - 1) * q**3
    if (a, b) == (2, 0): return q * (q - 1) * (q - 1)
    return q * (q - 1) * (W.eis(a, b, q) - W.product_locus(a, b, q, m) + W.endo(a, b, q) + W.lifts(a, b, q) + T_closed(a, b, q))
def main():
    bad = 0
    for (a, b) in sorted(polys, key=lambda t: (t[0] + t[1], t[1])):
        if a + b > 14: continue
        key = '%d,%d' % (a, b)
        if key not in W.Es: continue
        ok = all(E_closed(a, b, q) == int(W.Es[key][str(q)]) for q in qs)
        if not ok: bad += 1
        print('(%d,%d) closed form == data on %d primes: %s' % (a, b, len(qs), ok), flush=True)
    print('systems failing:', bad)
    if 'verify' in sys.argv: sys.exit()

    # ---- Step 1: decomposition of (s_7 - s_1)^2
    def power_sums_sym(top):
        e = [1, -A1, A2, -Q * A1, Q * Q]
        s = {1: e[1]}
        s[2] = e[1] * s[1] - 2 * e[2]; s[3] = e[1] * s[2] - e[2] * s[1] + 3 * e[3]; s[4] = e[1] * s[3] - e[2] * s[2] + e[3] * s[1] - 4 * e[4]
        for k in range(5, top + 1): s[k] = e[1] * s[k - 1] - e[2] * s[k - 2] + e[3] * s[k - 3] - e[4] * s[k - 4]
        return {k: expand(v) for k, v in s.items()}
    n = N_ARG
    s = power_sums_sym(n)
    target = expand((s[n] - s[1])**2)
    keys = [k for k in polys if k[0] + k[1] <= 2 * n and (k[0] + k[1]) % 2 == 0]
    cs = symbols('c0:%d' % len(keys))
    # coefficients c_ab are polynomials in q of degree <= n: write c = sum_j c_{ab,j} q^j
    unk = []; expr = 0
    for i, k in enumerate(keys):
        for j in range(0, n + 1):
            u = sp.Symbol('u_%d_%d_%d' % (k[0], k[1], j)); unk.append(u); expr += u * Q**j * polys[k]
    diff = Poly(expand(expr - target), A1, A2, Q)
    eqs = [c for c in diff.coeffs()]
    sol = sp.linsolve(eqs, unk)
    sol = list(sol)[0]
    cmap = {}
    for (u, val) in zip(unk, sol):
        _, a, b, j = u.name.split('_'); a, b, j = int(a), int(b), int(j)
        if val != 0: cmap.setdefault((a, b), 0); cmap[(a, b)] += val * Q**j
    free = [u for u in unk if any(u in sp.sympify(v).free_symbols for v in sol)]
    print('free parameters in the decomposition:', len(free))
    for k in sorted(cmap, key=lambda t: (t[0] + t[1], t[1])): print('  c_%d,%d(q) = %s' % (k[0], k[1], factor(cmap[k])))
    # Step 3
    Hq = {}
    for q in qs:
        Hq[q] = sum(int(cmap[k].subs(Q, q)) * E_closed(k[0], k[1], q) for k in cmap)
    # compare with direct
    import numpy as np
    hists = {}
    for fn in glob.glob(D + 'genus2_hist_*.npz'):
        qq = int(re.search(r'_(\d+)\.npz', fn).group(1)); z = np.load(fn)
        hists[qq] = [(int(x), int(y), int(w)) for x, y, w in zip(z['a1'], z['a2'], z['w'])]
    def psums(a1, a2, q, top):
        e = [1, -a1, a2, -q * a1, q * q]; t = {1: e[1]}
        t[2] = e[1] * t[1] - 2 * e[2]; t[3] = e[1] * t[2] - e[2] * t[1] + 3 * e[3]; t[4] = e[1] * t[3] - e[2] * t[2] + e[3] * t[1] - 4 * e[4]
        for k in range(5, top + 1): t[k] = e[1] * t[k - 1] - e[2] * t[k - 2] + e[3] * t[k - 3] - e[4] * t[k - 4]
        return t
    okH = True
    for q in qs:
        direct = sum(w * (psums(a1, a2, q, n)[n] - psums(a1, a2, q, n)[1])**2 for a1, a2, w in hists[q])
        if direct != Hq[q]: okH = False; print('H_%d mismatch at q =' % n, q, direct, Hq[q])
    print('H_%d closed form == direct on all primes: %s' % (n, okH))
    json.dump({str(k): str(v) for k, v in cmap.items()}, open(D + 'h%d_coeffs.json' % n, 'w'))


if __name__ == '__main__': main()
