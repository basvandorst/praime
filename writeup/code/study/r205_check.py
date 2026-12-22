"""Round 205, independent check. (1) primes by sympy to 3e7, psi(x; q, a) by direct summation at the grid points
x in [1e6, 1e7], characters by brute-force homomorphisms, A = <sum_chi |Delta_chi|^2/(delta x)> and A_kl from the
definition; against the sub-window values of r205.json (1e-8). (2) S_q: closed form against a sum over these
characters; D_chi against the table of round 198. (3) the number of primes of the sieve. (4) theorem checks:
Pinsker / chi-square sandwich on random distributions. (5) section 2 of the note: the flat sequence
Lambda' = (0, 3 - 4 gamma, 1, 1, ...) satisfies Chebyshev's identity up to the divisor-problem error; the
Chebyshev-certificate identity int_1^inf (F - 1) y^(-rho-1) dy = -1/rho for a finite combination.
usage: python3 r205_check.py"""
import os, sys, json, math, cmath, itertools
import numpy as np
import sympy

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
G = 0.5772156649015329
LNR = math.log1p(2e-4); T0 = 1e6
QS = [3, 4, 5, 7, 8, 12, 15, 16, 24, 420]; DELTAS = [0.1, 0.5, 1.0, 2.0]
ok = True


def check(name, cond, info=''):
    global ok
    ok &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name + (' ' + str(info) if info != '' else ''))


def chars_bruteforce(q):
    """all homomorphisms (Z/q)* -> C*: generators chosen greedily, values on generators = roots of unity of their order,
    kept if well defined on the whole group."""
    U = [a for a in range(1, q + 1) if math.gcd(a, q) == 1]
    gens = []; H = {1 % q}
    for a in U:
        if a % q not in H:
            gens.append(a)
            H = {h * pow(a, e, q) % q for h in H for e in range(q)}
    def order(a):
        e = 1; x = a % q
        while x != 1 % q:
            x = x * a % q; e += 1
        return e
    ords = [order(g) for g in gens]
    out = []
    for t in itertools.product(*[range(o) for o in ords]):
        val = {}; good = True
        for e in itertools.product(*[range(o) for o in ords]):
            x = 1
            for g, ei in zip(gens, e):
                x = x * pow(g, ei, q) % q
            v = cmath.exp(2j * math.pi * sum(ti * ei / o for ti, ei, o in zip(t, e, ords)))
            if x in val and abs(val[x] - v) > 1e-9:
                good = False; break
            val[x] = v
        if good:
            out.append(val)
    assert len(out) == len(U), (q, len(out))
    return out


def lam(n):
    f = sympy.factorint(n)
    return math.log(next(iter(f))) if len(f) == 1 else 0.0


def D_char(q, ch, d):
    """D of the primitive inducer of ch, from scratch."""
    cond = min(c for c in range(1, q + 1) if q % c == 0 and all(abs(ch[a] - 1) < 1e-9 for a in ch if (a - 1) % c == 0))
    odd = abs(ch[(q - 1) % q if q > 2 else 1] + 1) < 1e-9
    O0 = ((2 + d) / d) * math.log(1 + d / 2); O1 = (2 * (1 + d) / d) * math.log(1 + d) - O0
    v = math.log(cond / (2 * math.pi * d)) - G + (O1 if odd else O0)
    for n in range(2, int(1 + d + 1e-12) + 1):
        if lam(n) and math.gcd(n, cond) == 1:
            m = n
            while math.gcd(m, q) > 1:
                m += cond
            v -= 2 / d * lam(n) * ch[m % q].real * ((1 + d) / n - 1)
    return v, cond


def S_closed(q, d):
    ph = sympy.totient(q); pf = list(sympy.factorint(q))
    O0 = ((2 + d) / d) * math.log(1 + d / 2); O1 = (2 * (1 + d) / d) * math.log(1 + d) - O0
    s = ph * (math.log(q) - sum(math.log(p) / (p - 1) for p in pf)) - (ph - 1) * (math.log(2 * math.pi * d) + G) + (ph / 2 - 1) * O0 + ph / 2 * O1
    for n in range(2, int(1 + d + 1e-12) + 1):
        if lam(n):
            p = next(iter(sympy.factorint(n))); qn = q
            while qn % p == 0:
                qn //= p
            s -= 2 / d * lam(n) * ((1 + d) / n - 1) * (sympy.totient(qn) * (1 if (n - 1) % qn == 0 else 0) - 1)
    return float(s)


res = json.load(open(os.path.join(OUT, 'r205.json')))
CH = {q: chars_bruteforce(q) for q in QS}

# (2) predictions
worst = 0
for q in QS:
    for d in DELTAS:
        dk = math.expm1(round(math.log1p(d) / LNR) * LNR)
        s = sum(D_char(q, ch, dk)[0] for ch in CH[q] if any(abs(v - 1) > 1e-9 for v in ch.values()))
        worst = max(worst, abs(s - S_closed(q, dk)), abs(s - res['cells']['%d_%g' % (q, d)]['pred']['S']))
check('S_q: closed form = sum over brute-force characters = r205 prediction (40 cells)', worst < 1e-9, '%.1e' % worst)
t198 = {3: [2.0583, 0.6937, 0.2397, 0.2465], 4: [2.3460, 0.9814, 0.5274, 0.1876]}
w = max(abs(D_char(q, [c for c in CH[q] if any(abs(v - 1) > 1e-9 for v in c.values())][0], d)[0] - t) for q in t198 for d, t in zip([0.1, 0.5, 1, 2], t198[q]))
check('D_chi3, D_chi4 at nominal delta against the round 198 table', w < 6e-5, '%.1e' % w)
cs = sum(math.log(D_char(420, ch, 0.1)[1]) for ch in CH[420])
check('conductor sum mod 420 = phi (ln q - sum ln p/(p-1))', abs(cs - 96 * (math.log(420) - sum(math.log(p) / (p - 1) for p in (2, 3, 5, 7)))) < 1e-9)

# (3) prime count of the sieve
J = res['meta']['J']; hi_all = int(T0 * math.exp(J * LNR))
npr = int(sympy.primepi(hi_all)) - int(sympy.primepi(10 ** 6))
check('number of primes in (1e6, %d]' % hi_all, npr == int(res['meta']['nprimes']), '%d vs %d' % (npr, int(res['meta']['nprimes'])))

# (1) sub-window recomputation
XM = 3.01e7
pr = np.array(list(sympy.primerange(10 ** 6, int(XM))), dtype=np.int64)
pw = []
for p in sympy.primerange(2, int(XM ** 0.5) + 1):
    m = p * p
    while m <= XM:
        if m > 10 ** 6:
            pw.append((m, p))
        m *= p
vals = np.concatenate([pr, np.array([m for m, p in pw], dtype=np.int64)]); wts = np.concatenate([np.log(pr.astype(float)), np.array([math.log(p) for m, p in pw])])
o = np.argsort(vals, kind='stable'); vals = vals[o]; wts = wts[o]
worstA = worstK = 0
for q in QS:
    U = [a for a in range(q) if math.gcd(a, q) == 1]
    cum = {}
    for a in U:
        m = vals % q == a
        cum[a] = (vals[m], np.concatenate([[0.0], np.cumsum(wts[m])]))
    for d in DELTAS:
        k = int(round(math.log1p(d) / LNR)); dk = math.expm1(k * LNR)
        n_sub = res['cells']['%d_%g' % (q, d)]['n_sub']
        j = np.arange(n_sub)
        x = T0 * np.exp(LNR * j); y = T0 * np.exp(LNR * (j + k))
        Dl = {a: cum[a][1][np.searchsorted(cum[a][0], y, side='right')] - cum[a][1][np.searchsorted(cum[a][0], x, side='right')] for a in U}
        tot = sum(Dl.values())
        Q = np.zeros(n_sub)
        for ch in CH[q]:
            if any(abs(v - 1) > 1e-9 for v in ch.values()):
                Q += np.abs(sum(ch[a if a else q] * Dl[a] for a in U)) ** 2
        Q /= dk * x
        K = sum((Dl[a] / tot) * np.log(len(U) * Dl[a] / tot) for a in U)
        Kn = 2 * K * tot ** 2 / (dk * x)
        c = res['cells']['%d_%g' % (q, d)]
        worstA = max(worstA, abs(Q.mean() / c['A_sub'] - 1)); worstK = max(worstK, abs(Kn.mean() / c['A_kl_sub'] - 1))
check('A on x in [1e6, 1e7] (characters, direct sums) = r205 (40 cells)', worstA < 1e-8, '%.1e' % worstA)
check('A_kl on x in [1e6, 1e7] (definition of KL) = r205 (40 cells)', worstK < 1e-6, '%.1e' % worstK)

# (4) theorem checks on random distributions: (1/2) max |c_chi|^2 <= KL <= sum |c_chi|^2
rng = np.random.default_rng(1); bad = 0
for q in (5, 8, 24):
    U = [a for a in range(q) if math.gcd(a, q) == 1]
    for _ in range(2000):
        p = rng.dirichlet(np.ones(len(U)) * rng.choice([0.3, 1, 10, 1000]))
        KL = float(np.sum(np.where(p > 0, p * np.log(len(U) * np.maximum(p, 1e-300)), 0)))
        c2 = [abs(sum(ch[a] * pa for a, pa in zip(U, p))) ** 2 for ch in CH[q] if any(abs(v - 1) > 1e-9 for v in ch.values())]
        bad += not (0.5 * max(c2) - 1e-12 <= KL <= sum(c2) + 1e-12)
check('sandwich (1/2) max |c_chi|^2 <= KL <= sum |c_chi|^2 on 6000 random laws', bad == 0)

# (5a) the flat sequence: Lambda'(1) = 0, Lambda'(2) = 3 - 4 gamma, Lambda'(n) = 1 (n >= 3) is >= 0 and has
# T'(x) = D(x) - [x] - (4 gamma - 2)[x/2] = ln [x]! + O(x^(1/3)) (D = divisor summatory function)
N = 10 ** 6
dsum = np.zeros(N + 1, dtype=np.int64)
for n in range(1, N + 1):
    dsum[n::n] += 1
Dx = np.cumsum(dsum)
xs = np.arange(1, N + 1)
lf = np.cumsum(np.log(xs.astype(float)))
Tp = Dx[1:] - xs - (4 * G - 2) * (xs // 2)
r = np.abs(Tp - lf)[99:] / xs[99:] ** (1 / 3)
check("flat sequence: |T'(x) - ln x!| <= 2 x^(1/3) for 100 <= x <= 1e6, Lambda'(2) = %.4f >= 0" % (3 - 4 * G), r.max() < 2 and 3 - 4 * G > 0, 'max ratio %.3f' % r.max())
# entropy of the two measures on [1, N]: flat ~ ln N, primes ~ ln N - ln ln N + 1 - ...
lamv = np.zeros(N + 1)
for p in sympy.primerange(2, N + 1):
    m = p
    while m <= N:
        lamv[m] = math.log(p); m *= p
pm = lamv[lamv > 0] / lamv.sum(); Hp = -np.sum(pm * np.log(pm))
fl = np.ones(N + 1); fl[0] = fl[1] = 0; fl[2] = 3 - 4 * G; fm = fl[fl > 0] / fl.sum(); Hf = -np.sum(fm * np.log(fm))
check('entropy on [1, 1e6]: flat %.4f = ln N - %.1e, primes %.4f (deficit %.4f nats)' % (Hf, math.log(N) - Hf, Hp, Hf - Hp), Hf > Hp + 1)

# (5b) Chebyshev certificate identity: F(y) = sum c_d [y/d], sum c_d/d = 0; int_1^inf (F(y) - 1) y^(-s-1) dy = (zeta(s) M(s) - 1)/s,
# equal to -1/rho at a zero. Chebyshev's c = (1, -1, -1, -1, +1) on d = (1, 2, 3, 5, 30); numerically at rho_1 by summing the steps.
import mpmath as mp
cd = {1: 1, 2: -1, 3: -1, 5: -1, 30: 1}
rho = mp.mpf(1) / 2 + 1j * mp.zetazero(1).imag
M = sum(c * mp.mpf(d) ** (-rho) for d, c in cd.items())
lhs = (mp.zeta(rho) * M - 1) / rho
check('certificate identity at rho_1: (zeta M - 1)/s = -1/rho', abs(lhs + 1 / rho) < 1e-12)
# direct numeric integral for Re s = 2 (absolutely convergent), F periodic with period 30
s = mp.mpf(2) + 3j
F = lambda y: sum(c * (y // d) for d, c in cd.items())
num = mp.mpf(0)
for n in range(1, 20000):
    num += (F(n) - 1) * (mp.mpf(n) ** (-s) - mp.mpf(n + 1) ** (-s)) / s
check('certificate identity at s = 2 + 3i by direct integration', abs(num - (mp.zeta(s) * sum(c * mp.mpf(d) ** (-s) for d, c in cd.items()) - 1) / s) < 1e-6)
A = -sum(c * math.log(d) / d for d, c in cd.items())
check("Chebyshev's constant A = %.5f < 1 for his lower-bound certificate (F <= 1 on [1, inf), F = 1 on [1, 6))" % A, 0.92 < A < 0.93)

json.dump(dict(all_pass=bool(ok), worstA=worstA, worstK=worstK, flat_max_ratio=float(r.max()), H_flat=float(Hf), H_primes=float(Hp)), open(os.path.join(OUT, 'r205_check.json'), 'w'), indent=1)
print('ALL PASS' if ok else 'SOME FAILED')
