import sys, random, time
from fq import *
from core import *


def gen_L(K, rng, d, mode):
    while True:
        if mode == 'rand':
            L = rand_poly(K, rng, d)
        elif mode == 'rep':
            a = (d - 1) // 2
            b = rng.randint(1, max(1, a // 2))
            B = rand_poly(K, rng, b)
            rest = a - 2 * b
            if rest < 0:
                b = 0
                B = [1]
                rest = a
            Cc = rand_poly(K, rng, rest)
            A = pmul(K, ppow(K, B, 2), Cc)
            A = pscale(K, rng.randrange(1, K.q), A) if d % 2 == 0 else A
            if d % 2 == 0:
                A = rand_poly(K, rng, rng.randint(0, (d - 2) // 2), monic_=False)
                if rng.random() < 0.7 and deg(A) >= 2:
                    B = rand_poly(K, rng, 1)
                    A = pmul(K, ppow(K, B, 2), rand_poly(K, rng, deg(A) - 2, monic_=False))
            E = rand_poly(K, rng, d // 2) if d % 2 == 0 else rand_poly(K, rng, (d - 1) // 2, monic_=False)
            L = padd(pmul(K, E, E), pmul(K, [0, 1], pmul(K, A, A)))
            if deg(L) != d or L[-1] != 1:
                continue
        elif mode == 'd4a2':
            a = (d - 2) // 4
            A = rand_poly(K, rng, a, monic_=False)
            E = rand_poly(K, rng, d // 2)
            L = padd(pmul(K, E, E), pmul(K, [0, 1], pmul(K, A, A)))
        if pderiv(L):
            return L


def run_one(K, L, irr, rng, nF, kmax, stats, log):
    C = Comp(K, L, irr)
    a, d = C.a, C.d
    full = [2 * inf['mu'] - 1 for inf in C.info]
    wildx = [2 * inf['mu'] - 1 if inf['wild'] else 0 for inf in C.info]
    Fs = sample_F(C, rng, nF, kmax)
    epss = [C.eps(F) for F in Fs]
    res = {}
    def test(name, exps, use_s, shift=None):
        mod = C.modulus(exps)
        rows = []
        for F, e in zip(Fs, epss):
            ee = e
            if shift is not None:
                k = deg(F)
                if K.tr[K.mul[shift][F[k - 1]]]:
                    ee = -ee
            rows.append((C.datavec(F, mod, use_s), ee))
        return consistent(rows)
    res['T2'] = test('T2', full, True)
    res['b'] = test('b', wildx, True)
    if 4 * a + 2 > d or d % 2 == 1:
        res['a'] = test('a', full, False) and test('ab', wildx, False)
    if d == 4 * a + 2:
        lc = L[2 * a + 1]
        b1 = K.inv[K.mul[lc][lc]]
        ok = [c for c in range(K.q) if test('c', full, False, shift=c)]
        res['c'] = ok == [b1]
        res['c_nos'] = not test('cn', full, False)
    for i, inf in enumerate(C.info):
        if inf['one_e2']:
            ex = list(full)
            ex[i] = 0
            res.setdefault('d', True)
            res['d'] = res['d'] and not test('d', ex, True)
    js = []
    for i, inf in enumerate(C.info):
        jmin = None
        for j in range(0, full[i] + 1):
            ex = list(full)
            ex[i] = j
            if test('j', ex, True):
                jmin = j
                break
        js.append(jmin)
    res['jodd'] = all(j == 0 or j % 2 == 1 for j in js)
    res['tame_j0'] = all(js[i] == 0 for i, inf in enumerate(C.info) if not inf['wild'])
    for kk, vv in res.items():
        stats.setdefault(kk, [0, 0])
        stats[kk][0] += 1
        stats[kk][1] += 0 if vv else 1
        if not vv:
            log.write('FAIL %s q=%d L=%s A=%s R=%s info=%s js=%s\n' % (kk, K.q, L, C.A, C.R, C.info, js))
            log.flush()
    return C, js, Fs, epss


def main():
    r = int(sys.argv[1])
    seed = int(sys.argv[2])
    nL = int(sys.argv[3])
    dlo, dhi = int(sys.argv[4]), int(sys.argv[5])
    modes = sys.argv[6].split(',')
    K = Field(r)
    rng = random.Random(seed)
    irr = irreducibles(K, max(1, (dhi - 1) // 2))
    stats = {}
    log = open('t2_fail_q%d_s%d.txt' % (K.q, seed), 'w')
    t0 = time.time()
    nrows = 0
    from collections import Counter
    cats = Counter()
    for i in range(nL):
        d = rng.randint(dlo, dhi)
        mode = modes[i % len(modes)]
        if mode == 'd4a2' and d % 4 != 2:
            d = d - (d % 4) + 2
            if d < 2:
                d = 2
        L = gen_L(K, rng, d, mode)
        C = Comp(K, L, irr)
        cats['A_nonsqfree'] += any(m >= 2 for inf in C.info for c, j, m in inf['pts'])
        cats['repeated_cv'] += any(sum(c for c, j, m in inf['pts']) >= 2 for inf in C.info)
        cats['mu_ge2'] += any(inf['mu'] >= 2 for inf in C.info)
        cats['wild_e_ge4'] += any(j % 2 == 0 and j >= 4 for inf in C.info for c, j, m in inf['pts'])
        cats['nonrational_cv'] += any(deg(inf['pi']) >= 2 for inf in C.info)
        cats['two_wild_same_cv'] += any(sum(c for c, j, m in inf['pts'] if j % 2 == 0) >= 2 for inf in C.info)
        cats['d_4a2'] += d == 4 * C.a + 2
        cats['a0'] += C.a == 0
        D = 1 + K.r + K.r * sum(2 * inf['mu'] - 1 for inf in C.info)
        nF = 3 * D + 30
        run_one(K, L, irr, rng, nF, max(3, min(8, (2 * C.a + 3))), stats, log)
        nrows += nF
    print('q=%d seed=%d nL=%d d=%d..%d modes=%s rows=%d time=%.0fs' % (K.q, seed, nL, dlo, dhi, modes, nrows, time.time() - t0))
    print('  categories among tested L:', dict(cats))
    for kk in sorted(stats):
        print('  %-8s tested %4d  fail %d' % (kk, stats[kk][0], stats[kk][1]))


main()
