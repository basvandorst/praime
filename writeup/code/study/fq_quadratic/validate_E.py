"""Independent validation of E_{a,b}(q): brute force over ALL monic squarefree quintics h over F_q (no affine slice, no histogram),
point counts of y^2 = h(x) over F_q and F_{q^2} by direct enumeration (F_{q^2} = F_q[s]/(s^2 - nu)), a1 = -(N1 - q - 1) ... careful:
for a genus-2 curve with one point at infinity (deg h = 5):  #C(F_q) = q + 1 + a1  => a1 = #C(F_q) - q - 1  (sign convention: L(T) = 1 + a1 T + ...,
#C(F_{q^r}) = q^r + 1 - sum alpha_i^r, and sum alpha = -a1);  a2 = (a1^2 - s2)/2 with s2 = sum alpha^2 = q^2 + 1 - #C(F_{q^2}).
Then E_{a,b} = sum_h Tr V_{a,b}(a1, a2, q) with the polynomial from sp4_chars.pkl, compared to genus2_local_E.json.
Usage: validate_E.py q a,b [a,b ...]      (q = 7 or 11 is feasible: q^5 curves x q^2 points)
"""
import sys, pickle, json, itertools
import sympy as sp
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
q = int(sys.argv[1]); keys = sys.argv[2:]
A1, A2, Q = sp.symbols('a1 a2 q')
polys = {k: sp.lambdify((A1, A2, Q), sp.sympify(v)) for k, v in pickle.load(open(D + 'sp4_chars.pkl', 'rb')).items() if '%d,%d' % k in keys}
Es = json.load(open(D + 'genus2_local_E.json'))
nu = next(c for c in range(2, q) if pow(c, (q - 1) // 2, q) == q - 1)
sq1 = [0] * q
for x in range(q): sq1[x * x % q] += 1            # number of y in F_q with y^2 = v
# F_{q^2} elements (u, v) = u + v s, s^2 = nu;  squares count: number of (y) with y^2 = w
sq2 = {}
for u in range(q):
    for v in range(q):
        w = ((u * u + nu * v * v) % q, 2 * u * v % q)
        sq2[w] = sq2.get(w, 0) + 1
def h_eval1(c, x):  # monic quintic with coefficients c[0..4]
    r = 1
    for k in (4, 3, 2, 1, 0): r = (r * x + c[k]) % q
    return r
def h_eval2(c, u, v):
    ru, rv = 1, 0
    for k in (4, 3, 2, 1, 0):
        ru, rv = (ru * u + rv * v * nu + c[k]) % q, (ru * v + rv * u) % q
    return (ru, rv)
def squarefree(c):
    # gcd(h, h') over F_q
    h = list(c) + [1]; dh = [(k * h[k]) % q for k in range(1, 6)]
    def trim(a):
        while a and a[-1] == 0: a.pop()
        return a
    a, b = trim(h[:]), trim(dh)
    while b:
        while len(a) >= len(b):
            f = a[-1] * pow(b[-1], q - 2, q) % q; off = len(a) - len(b)
            for i in range(len(b)): a[off + i] = (a[off + i] - f * b[i]) % q
            a = trim(a)
            if not a: break
        a, b = b, a
    return len(a) == 1
tot = {k: 0 for k in polys}; cnt = 0
for c in itertools.product(range(q), repeat=5):
    if not squarefree(c): continue
    cnt += 1
    N1 = 1 + sum(sq1[h_eval1(c, x)] for x in range(q))
    N2 = 1 + sum(sq2.get(h_eval2(c, u, v), 0) for u in range(q) for v in range(q))
    a1 = N1 - q - 1; s2 = q * q + 1 - N2; a2 = (a1 * a1 - s2) // 2
    assert (a1 * a1 - s2) % 2 == 0
    for k, f in polys.items(): tot[k] += int(round(f(a1, a2, q)))
print('q = %d, squarefree monic quintics: %d (expected q^5 - q^4 = %d)' % (q, cnt, q**5 - q**4))
for k in polys:
    ref = int(Es['%d,%d' % k][str(q)])
    print('E_%d,%d(%d): brute force %d, histogram %d -> %s' % (k[0], k[1], q, tot[k], ref, 'MATCH' if tot[k] == ref else 'MISMATCH'))
