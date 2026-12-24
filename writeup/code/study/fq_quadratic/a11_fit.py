"""Closed form of e_c(A_{1,1}, V_{a,b}) from the brute-force values (m2_check.A11):
   e = sum_{i>j} m_ij e1(i) e1(j) + sum_i m_ii X_i,   e1(i) = e_c(A_1, V_i) = -S[i+2] - 1 (i even >= 2), L (i = 0), 0 (i odd);
   X_i in {Sym^2 e1(i), Lambda^2 e1(i)} in the lambda-ring: for the motive M = S[k] + 1 placed in odd degree,
   Sym^2(odd M) = -Lambda^2(M) as motive?  We test the four candidates per i numerically:
   P = e1(i)^2 ; t2 = Tr Frob_{q^2} on e1(i) = (Tr T_{q^2} on S_k - s_k q^{k-1}) + 1 ;  candidates (P + t2)/2, (P - t2)/2 and their negatives."""
import sys, json, sympy as sp
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import m2_check as M, w1_theory as W
tr2 = json.load(open(M.D + 'pari_tr2.json'))
def e1(i, q):
    if i == 0: return q
    if i % 2: return 0
    return -M.S(i + 2, q) - 1
def e1_frob2(i, q):   # trace of Frob_{q^2} on the motive e1(i)
    if i == 0: return q * q
    if i % 2: return 0
    k = i + 2
    t = (int(tr2[str(k)][str(q)]) - M.s(k) * q**(k - 1)) if M.s(k) > 0 else 0
    return -(t + 1)
qs = [3, 7, 11, 13, 17, 19, 23]
A = {q: M.A11(q) for q in qs}
print('brute-force A11 done', flush=True)
for ab in []:
    a, b = ab; m = W.branching(a, b)
    rows = []
    for q in qs:
        off = sum(c * e1(i, q) * e1(j, q) for (i, j), c in m.items() if i > j)
        diag = {i: c for (i, j), c in m.items() if i == j}
        resid = A[q][ab] - off
        cand = {}
        for name, sgn in (('Sym2', 1), ('Lam2', -1), ('-Sym2', None), ('-Lam2', None)):
            v = 0
            for i, c in diag.items():
                P = e1(i, q)**2; t2 = e1_frob2(i, q)
                x = sp.Rational(P + t2, 2) if name.endswith('Sym2') else sp.Rational(P - t2, 2)
                if name.startswith('-'): x = -x
                v += c * x
            cand[name] = (v == resid)
        rows.append(cand)
    summary = {n: all(r[n] for r in rows) for n in rows[0]}
    print('(%2d,%2d) diag multiplicities %s : %s' % (a, b, {i: c for (i, j), c in m.items() if i == j}, [n for n, ok in summary.items() if ok] or 'NO candidate; resid at q=7: %s' % (A[7][ab] - sum(c * e1(i, 7) * e1(j, 7) for (i, j), c in m.items() if i > j))), flush=True)

print('\n=== per-i choice of Sym2 (+) / Lam2 (-) on the diagonal ===')
import itertools
for ab in sorted(M.polys, key=lambda t: (t[0] + t[1], t[1])):
    a, b = ab; m = W.branching(a, b)
    diag = sorted(i for (i, j), c in m.items() if i == j)
    sols = []
    for signs in itertools.product((1, -1), repeat=len(diag)):
        ok = True
        for q in qs:
            off = sum(c * e1(i, q) * e1(j, q) * q**((a + b - i - j) // 2) for (i, j), c in m.items() if i > j)
            v = 0
            for i, sg in zip(diag, signs):
                e = (a + b - 2 * i) // 2; P = e1(i, q)**2; t2 = e1_frob2(i, q); v += m[(i, i)] * sp.Rational(P + sg * t2, 2) * q**e
            if off + v != A[q][ab]: ok = False; break
        if ok: sols.append(''.join('+' if s_ == 1 else '-' for s_ in signs))
    print('(%2d,%2d) diag i = %s : %s' % (a, b, diag, sols))
