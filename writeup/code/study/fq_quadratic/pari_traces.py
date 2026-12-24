"""Trace tables with PARI (cypari2): for weights k = 2..24 (even), the trace of T_q on
  S_k(Gamma0(1)), S_k(Gamma0(2))^new, S_k(Gamma0(4))^new, and the split of S_k(Gamma0(2))^new by the Atkin-Lehner w_2 eigenvalue (+/-),
for primes q <= 113.  Output JSON: traces[k][space][q].  Also the dimensions.
Trace of T_q on a newspace = sum over the eigenbasis of the q-th coefficient (normalised eigenforms); PARI's mftraceform gives it directly.
For the w_2 split: for each eigenform f in the newspace, the Atkin-Lehner eigenvalue w_2 = - a_2(f) / 2^{k/2 - 1} (for N = 2, newform): a_2 = -w_2 2^{k/2-1}.
"""
import json, cypari2
from sympy import primerange
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
QS = list(primerange(3, 114)); KS = list(range(2, 29, 2))
out = {'primes': QS, 'dims': {}, 'traces': {}}
for k in KS:
    out['traces'][k] = {}; out['dims'][k] = {}
    for N, label in [(1, 'G1'), (2, 'G2new'), (4, 'G4new')]:
        mf = pari('mfinit([%d,%d],0)' % (N, k))              # space 0 = newspace
        d = int(pari.mfdim(mf)); out['dims'][k][label] = d
        if d == 0:
            out['traces'][k][label] = {q: 0 for q in QS}; continue
        tf = pari.mftraceform([N, k], 0)
        co = pari.mfcoefs(tf, max(QS))
        out['traces'][k][label] = {q: int(co[q]) for q in QS}
    # w_2 split for level 2 newforms
    mf = pari('mfinit([2,%d],0)' % k); d = int(pari.mfdim(mf))
    plus = {q: 0 for q in QS}; minus = {q: 0 for q in QS}; dp = dm = 0
    if d > 0:
        for f in pari.mfeigenbasis(mf):
            co = pari.mfcoefs(f, max(QS))
            # coefficients may live in a number field; take the trace to Q via pari.trace if needed
            def tr(x):
                try: return int(x)
                except Exception: return int(pari.trace(x)) if pari.poldegree(pari.minpoly(x)) > 1 else int(x)
            a2 = pari.simplify(pari.liftall(co[2])); w2sign = -1 if pari.sign(pari.real(a2)) > 0 else 1    # a_2 = -w_2 2^{k/2-1} (rational; lift the POLMOD first)
            deg = int(pari.poldegree(pari.minpoly(co[3]))) if not pari.type(co[3]) == 't_INT' else 1
            for q in QS:
                v = tr(co[q])
                (plus if w2sign > 0 else minus)[q] += v
            if w2sign > 0: dp += max(deg, 1)
            else: dm += max(deg, 1)
    out['traces'][k]['G2new_plus'] = plus; out['traces'][k]['G2new_minus'] = minus; out['dims'][k]['G2new_plus'] = dp; out['dims'][k]['G2new_minus'] = dm
    print('k=%2d dims G1 %d, G2new %d (+%d/-%d), G4new %d; tr T_3: %s' % (k, out['dims'][k]['G1'], out['dims'][k]['G2new'], dp, dm, out['dims'][k]['G4new'],
          {lab: out['traces'][k][lab][3] for lab in ('G1', 'G2new', 'G4new', 'G2new_plus', 'G2new_minus')}), flush=True)
json.dump(out, open('pari_traces.json', 'w'))
print('saved pari_traces.json')
