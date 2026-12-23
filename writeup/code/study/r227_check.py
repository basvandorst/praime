#!/usr/bin/env python3
"""Round 227, independent check.

Usage:
  python3 r227_check.py selftest <scratch>   point counting and the own functional on 11a and 37a (before registration)
  python3 r227_check.py post     <scratch>   after r227.py score: recomputes the true coefficients of the blind curves by
                                             point counting (Legendre symbols), of Delta by the product formula, of the
                                             characters by own symbols; re-scores R1 and R2; re-derives the conductor and
                                             a_2 of every blind curve with an own implementation (mpmath digamma,
                                             Gauss-Legendre panels); writes writeup/data/study/r227_check.json
No PARI. Ends with PASS or FAIL; exit status 1 on failure.
"""
import sys, os, json, math
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, '..', '..', 'data', 'study'))
COEF = {'14a1': [1, 0, 1, 4, -6], '15a1': [1, 1, 1, -10, -10], '17a1': [1, -1, 1, -1, -14], '19a1': [0, 1, 1, -9, -15],
        '26a1': [1, 0, 1, -5, -8], '26b1': [1, -1, 1, -3, 3], '43a1': [0, 1, 1, 0, 0], '53a1': [1, -1, 1, 0, 0],
        '389a1': [0, 1, 1, -2, 0], '11a': [0, -1, 1, -10, -20], '37a': [0, 0, 1, -1, 0]}
COND = {'14a1': 14, '15a1': 15, '17a1': 17, '19a1': 19, '26a1': 26, '26b1': 26, '43a1': 43, '53a1': 53, '389a1': 389,
        '11a': 11, '37a': 37}
checks = []


def chk(name, ok, val=''):
    checks.append((name, bool(ok))); print(('ok   ' if ok else 'FAIL ') + name, val, flush=True)


def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(p) for p in np.nonzero(s)[0]]


def ap_count(c, p):
    """a_p = p - #{affine points of y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6 over F_p}."""
    a1, a2, a3, a4, a6 = c
    if p == 2:
        cnt = sum(1 for x in range(2) for y in range(2) if (y * y + a1 * x * y + a3 * y - x ** 3 - a2 * x * x - a4 * x - a6) % 2 == 0)
        return 2 - cnt
    b2 = a1 * a1 + 4 * a2; b4 = 2 * a4 + a1 * a3; b6 = a3 * a3 + 4 * a6
    x = np.arange(p, dtype=object)
    f = np.array([(4 * v * v * v + b2 * v * v + 2 * b4 * v + b6) % p for v in range(p)], dtype=np.int64)
    sq = np.zeros(p, dtype=np.int8)
    sq[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1          # quadratic residues
    leg = np.where(f == 0, 0, np.where(sq[f] == 1, 1, -1))
    return -int(leg.sum())


def disc(c):
    a1, a2, a3, a4, a6 = c
    b2 = a1 * a1 + 4 * a2; b4 = 2 * a4 + a1 * a3; b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    return -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6


def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def kron(D, p):
    if p == 2:
        return 0 if D % 2 == 0 else (1 if D % 8 in (1, 7) else -1)
    return jacobi(D, p)


def conrey(q, a, n):
    """chi_q(a, n) for an odd prime q: exp(2 pi i log_g(a) log_g(n)/(q - 1)), g the least primitive root."""
    if n % q == 0:
        return 0j
    for g in range(2, q):
        if len({pow(g, k, q) for k in range(q - 1)}) == q - 1:
            break
    lg = {pow(g, k, q): k for k in range(q - 1)}
    e = lg[a % q] * lg[n % q] / (q - 1)
    return complex(math.cos(2 * math.pi * e), math.sin(2 * math.pi * e))


def tau_list(n):
    c = np.zeros(n + 1, dtype=object); c[0] = 1
    for m in range(1, n + 1):
        for _ in range(24):
            for j in range(n, m - 1, -1):
                c[j] -= c[j - m]
    return [0] + [int(v) for v in c[:n]]                 # tau(k) = coefficient of q^(k-1) of prod (1 - q^m)^24


def read_list(path):
    T = None; g = []
    for line in open(path):
        if line.startswith('#'):
            T = float(line.split()[2])
        elif line.strip():
            g.append(float(line))
    return T, np.array(g)


def own_functional(path, u, c=6.0):
    """Returns (F(u) - Gamma part(u)) / kappa(0) for the weight-2 smooth part, with ln N kappa(u) NOT subtracted:
       at u = 0 this is ln N; at u = ln 2 it is -Lambda_f(2)/sqrt(2)."""
    T, g = read_list(path)
    sigma = T / c
    r0 = int(np.sum(g == 0)); gp = g[g > 0]
    F = r0 + 2 * float(np.sum(np.exp(-gp * gp / (2 * sigma * sigma)) * np.cos(gp * u)))
    xs, ws = np.polynomial.legendre.leggauss(16)
    tot = mp.mpf(0); h = 4.0
    nb = int(math.ceil(9 * sigma / h))
    for b in range(nb):
        for xi, wi in zip(xs, ws):
            r = h * (b + 0.5 + 0.5 * xi)
            phi = -2 * mp.log(2 * mp.pi) + 2 * mp.re(mp.digamma(mp.mpc(1, r)))
            tot += wi * 0.5 * h * mp.exp(-r * r / (2 * sigma * sigma)) * mp.cos(r * u) * phi
    gam = float(tot / mp.pi)
    kap0 = sigma / math.sqrt(2 * math.pi)
    return (F - gam) / kap0, math.exp(-0.5 * (sigma * u) ** 2)


def selftest(scr):
    for nm, want in (('11a', [-2, -1, 1, -2, 1, 4, -2, 0, -1, 0]), ('37a', [-2, -3, -2, -1, -5, -2, 0, 0, 2, 6])):
        got = [ap_count(COEF[nm], p) for p in primes_upto(29)]
        chk(f'{nm}: a_p by point counting, p <= 29', got == want, got)
        d = disc(COEF[nm])
        chk(f'{nm}: primes of the discriminant = primes of the conductor', {p for p in primes_upto(400) if d % p == 0} == {p for p in primes_upto(400) if COND[nm] % p == 0}, d)
        v0, _ = own_functional(f'{scr}/val_{nm}.txt', 0.0)
        chk(f'{nm}: conductor by the own functional (T of the list)', abs(math.exp(v0) - COND[nm]) < 1e-4, math.exp(v0))
        v2, k2 = own_functional(f'{scr}/val_{nm}.txt', math.log(2))
        a2 = -(v2 - v0 * k2) * math.sqrt(2) * math.sqrt(2) / math.log(2)
        chk(f'{nm}: a_2 by the own functional', abs(a2 - want[0]) < 1e-4, a2)
    chk('tau(2..7) = -24, 252, -1472, 4830, -6048, -16744', tau_list(8)[2:8] == [-24, 252, -1472, 4830, -6048, -16744])
    chk('kronecker(-4, 3) = -1, (5/11) = 1, (8/7) = 1', (kron(-4, 3), kron(5, 11), kron(8, 7)) == (-1, 1, 1))


def post(scr):
    key = json.load(open(f'{scr}/key/key.json'))
    score = json.load(open(os.path.join(OUT, 'r227_score.json')))
    srow = {r['file']: r for r in score['rows']}
    out = {}
    tau = None
    for nm in sorted(key):
        k = key[nm]
        if 'control' in k:
            continue
        rec = json.load(open(f'{scr}/rec/{nm[:-4]}.json'))
        lab = k['label']; claims = rec['claims']; wrong = []
        if k['kind'] == 'curve':
            d = disc(COEF[lab]); bad = {p for p in primes_upto(1000) if d % p == 0}
            chk(f'{nm} ({lab}): primes of the discriminant = primes of the conductor {COND[lab]}', bad == {p for p in primes_upto(1000) if COND[lab] % p == 0})
            for ps, c in claims.items():
                if ap_count(COEF[lab], int(ps)) != int(c['value']):
                    wrong.append(int(ps))
            ok_s = rec['cls'] == ['d2', 2] and rec['conductor'] == COND[lab] and abs(rec['conductor_est'] - COND[lab]) < 0.1 \
                and rec['central_order'] == {'43a1': 1, '53a1': 1, '389a1': 2}.get(lab, 0)
            v0, _ = own_functional(f'{scr}/blind/{nm}', 0.0)
            v2, k2 = own_functional(f'{scr}/blind/{nm}', math.log(2))
            a2 = -(v2 - v0 * k2) * 2 / math.log(2)
            chk(f'{nm} ({lab}): conductor by the own functional = {COND[lab]} to 1e-3', abs(math.exp(v0) - COND[lab]) < 1e-3, f'{math.exp(v0):.7f}')
            chk(f'{nm} ({lab}): a_2 by the own functional = point count to 1e-3, and = the claim', abs(a2 - ap_count(COEF[lab], 2)) < 1e-3 and int(claims['2']['value']) == ap_count(COEF[lab], 2), f'{a2:.7f}')
            out[nm] = dict(label=lab, N_own=math.exp(v0), a2_own=a2)
        elif k['kind'] == 'form':
            if tau is None:
                tau = tau_list(110)
            for ps, c in claims.items():
                if int(ps) > 109 or tau[int(ps)] != int(c['value']):
                    wrong.append(int(ps))
            ok_s = rec['cls'] == ['d2', 12] and rec['conductor'] == 1 and abs(rec['conductor_est'] - 1) < 0.1 and rec['central_order'] == 0
        else:
            if lab.startswith('kronecker'):
                D = int(lab[lab.index('(') + 1:lab.index(',')])
                for ps, c in claims.items():
                    if abs(complex(*c['value']) - kron(D, int(ps))) > 1e-9:
                        wrong.append(int(ps))
                ok_s = rec['cls'] == ['d1', 1 if D < 0 else 0] and rec['conductor'] == abs(D) and rec['central_order'] == 0
            else:
                q = int(lab[lab.index('_') + 1:lab.index('(')]); a = int(lab[lab.index('(') + 1:lab.index(',')])
                for ps, c in claims.items():
                    if abs(complex(*c['value']) - conrey(q, a, int(ps))) > 1e-9:
                        wrong.append(int(ps))
                par = 0 if abs(conrey(q, a, q - 1) - 1) < 1e-9 else 1
                ok_s = rec['cls'] == ['d1', par] and rec['conductor'] == q and rec['central_order'] == 0
            ok_s = ok_s and abs(rec['conductor_est'] - rec['conductor']) < 0.1
        chk(f'{nm} ({lab}, T = {k["T"]}): R1 class, conductor, central order', ok_s, f'{rec["cls"]} {rec["conductor_est"]:.7f} {rec["central_order"]}')
        chk(f'{nm} ({lab}): R2 no wrong claim among {len(claims)} (own coefficients)', not wrong, wrong[:5])
        chk(f'{nm} ({lab}): R2 number claimed {len(claims)} >= {srow[nm]["need"]}', len(claims) >= srow[nm]['need'])
        chk(f'{nm} ({lab}): agrees with r227.py score', srow[nm]['n_claimed'] == len(claims) and len(srow[nm]['wrong']) == len(wrong) and srow[nm]['ok_struct'] == ok_s)
        out.setdefault(nm, {}).update(label=lab, n_claimed=len(claims), wrong=wrong, ok_struct=bool(ok_s))
    json.dump(dict(objects=out, checks=checks), open(os.path.join(OUT, 'r227_check.json'), 'w'), indent=1)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in ('selftest', 'post'):
        sys.stderr.write(__doc__); sys.exit(2)
    {'selftest': selftest, 'post': post}[sys.argv[1]](sys.argv[2])
    nf = sum(1 for _, ok in checks if not ok)
    print(f'{len(checks) - nf} of {len(checks)} checks pass'); print('PASS' if nf == 0 else 'FAIL')
    sys.exit(0 if nf == 0 else 1)
