"""Cubic family to larger primes and the quartic family.
Cubic:  M_{2k} = sum over squarefree monic cubics h of a(h)^{2k}, a = (-1)^((q+1)/2) sum_t chi2(h(t)); k <= 7.
Quartic: N_{2k} = sum over squarefree monic quartics h of b(h)^{2k}, b = -1 - sum_t chi2(h(t))  (L(u,chi_h) = (1-u)(1 - b u + q u^2)).
Fits: q M_{2k}/#  with # = q^2(q-1):   polynomial of degree k+1 + tau(q) (alpha + beta q + ...) + a16(q) (...) for weights >= 16.
      q N_{2k}/#4 with #4 = q^3(q-1):  same ansatz (the right normalisation is checked by the fit residual on held-out primes).
Cusp forms of level 1: weight 12 tau = Delta, weight 16 a16 = Delta E_4, weight 18 a18 = Delta E_6 (unique normalised eigenforms).
"""
import sys
from fractions import Fraction
from sympy import Matrix, Rational, primerange, divisor_sigma

def chi2tab(q): return [0] + [1 if pow(c, (q - 1) // 2, q) == 1 else -1 for c in range(1, q)]

def cubic_moments(q, K):
    ch = chi2tab(q); M = [0] * (K + 1); cnt = 0
    for b in range(q):
        for c in range(q):
            for d in range(q):
                if (b*b*c*c - 4*c**3 - 4*b**3*d - 27*d*d + 18*b*c*d) % q == 0: continue
                cnt += 1
                S = sum(ch[(t**3 + b*t*t + c*t + d) % q] for t in range(q))
                a = -S if q % 4 == 1 else S
                p = 1; a2 = a * a
                for k in range(K + 1): M[k] += p; p *= a2
    return M, cnt

def quartic_moments(q, K):
    ch = chi2tab(q); N = [0] * (K + 1); cnt = 0
    # squarefree test via gcd(h, h') in F_q[t]
    def pmod(a, b):
        a = a[:]
        while len(a) >= len(b):
            if a[-1] % q:
                f = a[-1] * pow(b[-1], q - 2, q) % q; off = len(a) - len(b)
                for i in range(len(b)): a[off + i] = (a[off + i] - f * b[i]) % q
            a.pop()
        while a and a[-1] == 0: a.pop()
        return a
    def sqfree(h):
        dh = [(i * h[i]) % q for i in range(1, len(h))]
        while dh and dh[-1] == 0: dh.pop()
        a, b = h[:], dh
        while b: a, b = b, pmod(a, b)
        return len(a) == 1
    for e in range(q):
        for b in range(q):
            for c in range(q):
                for d in range(q):
                    h = [d, c, b, e, 1]
                    if not sqfree(h): continue
                    cnt += 1
                    S = sum(ch[(((t + e) * t + b) * t * t + c * t + d) % q] for t in range(q))
                    bb = -1 - S
                    p = 1; b2 = bb * bb
                    for k in range(K + 1): N[k] += p; p *= b2
    return N, cnt

def cusp_coeffs(n, which):
    # q-expansions up to n: Delta, Delta*E4, Delta*E6
    Nn = n + 1
    poly = [0] * Nn; poly[0] = 1
    for k in range(1, Nn):
        for _ in range(24):
            for i in range(Nn - 1, k - 1, -1): poly[i] -= poly[i - k]
    delta = [0] + poly[:Nn - 1]
    if which == 12: return delta
    E = [1] + [(240 if which == 16 else -504) * int(divisor_sigma(m, 3 if which == 16 else 5)) for m in range(1, Nn)]
    out = [0] * Nn
    for i in range(Nn):
        if delta[i]:
            for j in range(Nn - i): out[i + j] += delta[i] * E[j]
    return out

def fit(name, data, k, extra_cols, fitq, testq):
    rows = []; rhs = []
    for q in fitq:
        rows.append([Rational(q) ** j for j in range(k + 2)] + [Rational(x(q)) for x in extra_cols]); rhs.append(data[q])
    A = Matrix(rows); bvec = Matrix(rhs)
    if A.rows < A.cols: print(name, 'underdetermined'); return
    sol = A.solve_least_squares(bvec) if A.rows > A.cols else A.solve(bvec)
    resid = max(abs(x) for x in (A * sol - bvec))
    tests = [str(sum(sol[j] * Rational(q) ** j for j in range(k + 2)) + sum(sol[k + 2 + i] * x(q) for i, x in enumerate(extra_cols)) - data[q]) for q in testq]
    print('%s: poly %s  extra %s  fit resid %s  held-out resid %s' % (name, [str(x) for x in sol[:k + 2]], [str(x) for x in sol[k + 2:]], resid, tests), flush=True)

if __name__ == '__main__':
    K = 7; PMAX = 61
    tau = cusp_coeffs(PMAX, 12); a16 = cusp_coeffs(PMAX, 16); a18 = cusp_coeffs(PMAX, 18)
    T = lambda q: tau[q]; Tq = lambda q: tau[q] * q; Tq2 = lambda q: tau[q] * q * q; A16 = lambda q: a16[q]; A18 = lambda q: a18[q]
    ps = list(primerange(3, PMAX + 1))
    cub = {}; qua = {}
    for q in ps:
        M, cnt = cubic_moments(q, K); cub[q] = [Rational(q * M[k], cnt) for k in range(K + 1)]
        if q <= 23:
            N, cnt4 = quartic_moments(q, 5); qua[q] = [Rational(q * N[k], cnt4) for k in range(6)]
            print('q=%d cubic #=%d quartic #=%d  qN/#4 = %s' % (q, cnt, cnt4, [str(x) for x in qua[q][1:]]), flush=True)
        else:
            print('q=%d cubic done' % q, flush=True)
    testq = ps[-3:]; fitq = ps[:-3]
    print('--- cubic family, q M_{2k}/(q^2 (q-1)) ---')
    for k, extra in [(1, []), (2, []), (3, []), (4, []), (5, [T]), (6, [T, Tq]), (7, [T, Tq, Tq2, A16])]:
        fit('M_%d' % (2 * k), {q: cub[q][k] for q in ps}, k, extra, fitq, testq)
    qps = [q for q in ps if q <= 23]; qtest = qps[-2:]; qfit = qps[:-2]
    print('--- quartic family, q N_{2k}/(q^3 (q-1)) ---')
    for k, extra in [(1, []), (2, []), (3, []), (4, []), (5, [T])]:
        fit('N_%d' % (2 * k), {q: qua[q][k] for q in qps}, k, extra, qfit, qtest)
