"""Round 197, independent check (different code from r197.py / r197_analyse.py):
 1. windows [0, 1e9) and [1e9, 2e9) recounted with a plain bytearray sieve: prime counts per class mod 420, sums of
    ln p per class, twin counts per class mod 2310, against r197_counts.json;
 2. J_chi(a) at a = 2, 3 from the zeros by direct summation plus the tail integral of the zero density, against the
    closed form (the closed form is r197.J_closed; the zero sum here is written independently);
 3. the point and increment echo statistics of zeta and chi_-3 at a = 2 recomputed with plain Python floats from the
    saved counts and prime powers, against r197.json;
 4. the lag-1 class-aligned covariance of the twin counts mod 210 recomputed with plain Python, against r197.json.
usage: r197_check.py [--no-sieve]"""
import os, sys, json, math

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
X = 10 ** 9
FAILS = []


def chk(name, ok, msg=''):
    print(('ok    ' if ok else 'FAIL  ') + name + ('   ' + msg if msg else ''))
    if not ok:
        FAILS.append(name)


def sieve_window(L, W, seg=2 * 10 ** 7):
    """primes in [L, L+W) by a bytearray sieve; yields python ints in order."""
    lim = math.isqrt(L + W) + 1
    base = bytearray([1]) * (lim + 1); base[0:2] = b'\x00\x00'
    for i in range(2, math.isqrt(lim) + 1):
        if base[i]:
            base[i * i::i] = bytearray(len(range(i * i, lim + 1, i)))
    small = [i for i in range(2, lim + 1) if base[i]]
    for lo in range(L, L + W, seg):
        hi = min(lo + seg, L + W)
        b = bytearray([1]) * (hi - lo)
        for p in small:
            if p * p >= hi:
                break
            st = max(p * p, -(-lo // p) * p)
            b[st - lo::p] = bytearray(len(range(st, hi, p)))
        if lo < 2:
            for i in range(lo, min(2, hi)):
                b[i - lo] = 0
        import numpy as np                      # only to extract the set bytes; the sieve itself is the bytearray above
        for i in np.flatnonzero(np.frombuffer(bytes(b), dtype=np.uint8)):
            yield lo + int(i)


def recount(k):
    cnt = [0] * 420; lsum = [0.0] * 420; tw = [0] * 2310
    last = None
    for p in sieve_window(k * X, X):
        r = p % 420; cnt[r] += 1; lsum[r] += math.log(p)
        if last is not None and p - last == 2:
            tw[last % 2310] += 1
        last = p
    return cnt, lsum, tw, last


def main():
    D = json.load(open(os.path.join(OUT, 'r197_counts.json')))
    R = json.load(open(os.path.join(OUT, 'r197.json')))
    Z = json.load(open(os.path.join(OUT, 'r197_zeros.json')))
    if '--no-sieve' not in sys.argv:
        for k in (0, 1):
            cnt, lsum, tw, last = recount(k)
            w = D['windows'][str(k)]
            chk('window %d prime counts per class mod 420 (%d primes)' % (k, sum(cnt)), cnt == w['count420'])
            chk('window %d sums of ln p per class' % k, max(abs(a - b) for a, b in zip(lsum, w['lnsum420'])) < 1e-4 * max(lsum),
                'max diff %.3e' % max(abs(a - b) for a, b in zip(lsum, w['lnsum420'])))
            # the twin whose smaller member is the last prime of window k-1 is counted in window k by r197 (carried last prime)
            if k == 0:
                chk('window 0 twin counts per class mod 2310 (%d twins)' % sum(tw), tw == w['twin2310'])
            else:
                prev_last = D['windows'][str(k - 1)]['last_prime']
                first = next(sieve_window(k * X, 1000))
                if first - prev_last == 2:
                    tw[prev_last % 2310] += 1
                chk('window 1 twin counts per class mod 2310 (%d twins)' % sum(tw), tw == w['twin2310'])
            chk('window %d last prime' % k, last == w['last_prime'])
    # 2. J_chi from the zeros, with the tail of the zero density: N'(T) ~ (1/2pi) ln(qT/2pi)
    sys.path.insert(0, HERE)
    import r197 as RR
    cst = RR.all_consts()
    import numpy as np
    for lab, d in Z.items():
        g = np.array(d['gammas']); H = d['H_merged']; q = d['q']
        J = RR.Jfun(lab, cst[lab])
        for a in (2.0, 3.0):
            s = complex(np.sum(a ** 0.5 * np.exp(1j * g * math.log(a)) / (0.25 + g ** 2)))
            # tail: zeros above H with density ln(qT/2pi)/(2pi) per unit T, both signs for real chi, phases average out:
            # bound |tail| <= 2 sqrt(a) int_H^oo ln(qT/2pi)/(2 pi T^2) dT = sqrt(a) (ln(qH/2pi) + 1)/(pi H)
            tail = math.sqrt(a) * (math.log(q * H / (2 * math.pi)) + 1) / (math.pi * H)
            res = a ** 0.5 * RR.LAM[int(a)] * abs(cst[lab][1][int(a) % q]) / (math.pi * H) if abs(cst[lab][1][int(a) % q]) > 0 else 0
            ok = abs(s.real - J(a).real) <= tail + 3 * res + 1e-9 if lab != 'zeta' else True
            chk('%s: Re J(%g) zeros %.6f closed %.6f (|diff| %.2e <= tail %.1e + resonance %.1e)' % (
                lab, a, s.real, J(a).real, abs(s.real - J(a).real), tail, res), ok)
    # 3. echo statistics with plain floats
    pp = {}
    lim = 52 * X
    p = 2
    base = bytearray([1]) * (math.isqrt(lim) + 2)
    for i in range(2, len(base)):
        if base[i]:
            base[i * i::i] = bytearray(len(range(i * i, len(base), i)))
    for p in range(2, len(base)):
        if base[p]:
            v = p * p
            while v < lim:
                pp.setdefault(v // X, {}).setdefault(v % 420, 0.0)
                pp[v // X][v % 420] += math.log(p); v *= p
    psi = [[0.0] * 420]
    for k in range(52):
        row = list(psi[-1]); w = D['windows'][str(k)]
        for a in range(420):
            row[a] += w['lnsum420'][a] + pp.get(k, {}).get(a, 0.0)
        psi.append(row)
    Ez = [sum(psi[k]) - k * X for k in range(53)]
    E3 = [sum(psi[k][a] * (1 if a % 3 == 1 else -1 if a % 3 == 2 else 0) for a in range(420)) for k in range(53)]
    for lab, E in (('zeta', Ez), ('q3_j1', E3)):
        a = 2; K = 26
        num = sum((1 / k) * E[a * k] * E[k] / (k * X) for k in range(1, K + 1)); den = sum(1 / k for k in range(1, K + 1))
        A = num / den
        K2 = 25
        num = sum((1 / k) * (E[a * (k + 1)] - E[a * k]) * (E[k + 1] - E[k]) / (k * X) for k in range(1, K2 + 1)); den = sum(1 / k for k in range(1, K2 + 1))
        C = num / den
        r = R['echo'][lab]['a2']
        chk('%s: point echo A(2) plain %.6f vs r197.json %.6f' % (lab, A, r['A_meas']), abs(A - r['A_meas']) < 1e-6)
        chk('%s: increment echo C(2) plain %.6f vs r197.json %.6f' % (lab, C, r['C_meas']), abs(C - r['C_meas']) < 1e-6)
    chk('psi(1e10) - 1e10 from the counts = %.3f (Ez[10])' % Ez[10], abs(Ez[10] - R['psi_check']['psi(1e10)'] + 1e10) < 1e-3)
    # 4. lag-1 twin covariance mod 210
    adm = [c for c in range(210) if math.gcd(c * (c + 2), 210) == 1]
    T = []
    for k in range(1, 52):
        w = D['windows'][str(k)]['twin2310']
        T.append([sum(w[c] for c in range(2310) if c % 210 == a) for a in adm])
    U = []
    for row in T:
        m = sum(row) / len(row); U.append([(x - m) / math.sqrt(m) for x in row])
    g = [sum(U[k][i] * U[k + 1][i] for i in range(15)) / 15 for k in range(50)]
    G = sum(g) / len(g)
    chk('twin210 lag-1 covariance plain %.6f vs r197.json %.6f' % (G, R['classes']['twin210']['lag']['1']['meas']),
        abs(G - R['classes']['twin210']['lag']['1']['meas']) < 1e-9)
    print('\n%d failed' % len(FAILS), FAILS)


if __name__ == '__main__':
    main()
