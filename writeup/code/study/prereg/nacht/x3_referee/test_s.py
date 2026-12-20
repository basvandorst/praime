import sys, random
from fq import *
from core import *
from f2 import compose2, lam2, gcd2


def fit(C, Fs, epss, exps, use_s):
    mod = C.modulus(exps)
    return consistent([(C.datavec(F, mod, use_s), e) for F, e in zip(Fs, epss)])


def enum_monic(K, k):
    for code in range(K.q ** k):
        f = []
        c = code
        for _ in range(k):
            f.append(c % K.q)
            c //= K.q
        f.append(1)
        yield f


def toint(f):
    return sum(c << i for i, c in enumerate(f))


def series_div(num, den, n):
    out = []
    num = list(num) + [0] * n
    for i in range(n):
        c = num[i] * den[0]
        out.append(c)
        for j in range(1, len(den)):
            if i + j < len(num):
                num[i + j] -= c * den[j]
    return out


def main():
    r = int(sys.argv[1])
    seed = int(sys.argv[2])
    nL = int(sys.argv[3])
    dlo, dhi = int(sys.argv[4]), int(sys.argv[5])
    kcap = int(sys.argv[6])
    K = Field(r)
    rng = random.Random(seed)
    irr = irreducibles(K, max(1, (dhi - 1) // 2))
    cnt = dict(L=0, nonTB=0, coarse_ok=0, coarse_tested=0, sharp_ok=0, sharp_tested=0, alleven_zero=0, alleven_tested=0, gf_ok=0, gf_tested=0, gf_all_ok=0, tb_sum_nonzero=0, tb=0)
    fails = []
    while cnt['L'] < nL:
        d = rng.randint(dlo, dhi)
        L = rand_poly(K, rng, d)
        if not pderiv(L):
            continue
        C = Comp(K, L, irr)
        a = C.a
        full = [2 * inf['mu'] - 1 for inf in C.info]
        D = 1 + K.r + K.r * sum(full)
        Fs = sample_F(C, rng, 3 * D + 40, 2 * a + 3)
        epss = [C.eps(F) for F in Fs]
        assert fit(C, Fs, epss, full, True)
        b1nz = not fit(C, Fs, epss, full, False)
        js = []
        for i in range(len(full)):
            for j in range(full[i] + 1):
                ex = list(full)
                ex[i] = j
                if fit(C, Fs, epss, ex, True):
                    js.append(j)
                    break
        tb = (not b1nz) and all(j == 0 for j in js)
        kstar = sum((j + 1) * deg(inf['pi']) for j, inf in zip(js, C.info) if j > 0) + (1 if b1nz else 0) + sum(deg(inf['pi']) for j, inf in zip(js, C.info) if j == 0)
        kmax = min(kcap, max(kstar, 2 * a + 1) + 1)
        if K.q ** kmax > 5000:
            continue
        cnt['L'] += 1
        S, Sall, Slam = [], [], []
        for k in range(0, kmax + 1):
            s = sall = slam = 0
            for F in enum_monic(K, k):
                FL = compose(K, F, L) if K.q > 2 else None
                if K.q == 2:
                    fi, Li = toint(F), toint(L)
                    FLi = compose2(fi, Li)
                    lfl = lam2(FLi)
                    lf = lam2(fi)
                else:
                    lfl = lam(K, FL)
                    lf = lam(K, F)
                sall += lfl
                if C.coprime(F):
                    s += lfl * (lf if d % 2 else 1)
                    slam += lfl
            S.append(s)
            Sall.append(sall)
            Slam.append(slam)
        if tb:
            cnt['tb'] += 1
            cnt['tb_sum_nonzero'] += all(x != 0 for x in S)
            continue
        cnt['nonTB'] += 1
        k0 = 2 * a + (1 if b1nz else 0)
        if k0 <= kmax:
            cnt['coarse_tested'] += 1
            ok = all(S[k] == 0 for k in range(k0, kmax + 1))
            cnt['coarse_ok'] += ok
            if not ok:
                fails.append(('coarse', L, S, js, b1nz))
        if kstar <= kmax and kstar >= 1:
            cnt['sharp_tested'] += 1
            ok = all(S[k] == 0 for k in range(kstar, kmax + 1)) and S[kstar - 1] != 0
            cnt['sharp_ok'] += ok
            if not ok:
                fails.append(('sharp', L, S, js, b1nz, kstar, [inf['pi'] for inf in C.info]))
        if d % 2 == 0 and a > 0 and k0 <= kmax:
            cnt['alleven_tested'] += 1
            cnt['alleven_zero'] += all(Sall[k] == 0 for k in range(k0, kmax + 1))
        if d % 2 == 1 and kstar <= kmax:
            E = S[:kstar]
            Zr = [1]
            for inf in C.info:
                p = deg(inf['pi'])
                nz = [0] * (len(Zr) + p)
                for i, c in enumerate(Zr):
                    nz[i] += c
                    nz[i + p] -= c
                Zr = nz
            num = [0] * (2 * len(Zr))
            for i, c in enumerate(Zr):
                num[2 * i] += c
            geo = [K.q ** (i // 2) if i % 2 == 0 else 0 for i in range(kmax + 1)]
            numz = [sum(num[j] * geo[i - j] for j in range(min(i, len(num) - 1) + 1)) for i in range(kmax + 1)]
            pred = series_div(numz, E, kmax + 1)
            cnt['gf_tested'] += 1
            cnt['gf_ok'] += pred == Slam[:kmax + 1]
            cnt['gf_all_ok'] += pred == Sall[:kmax + 1]
            if pred != Slam[:kmax + 1]:
                fails.append(('gf', L, pred, Slam, Sall, E))
    print('q=%d seed=%d d=%d..%d' % (K.q, seed, dlo, dhi), cnt)
    for f in fails[:10]:
        print('FAIL', f)


main()
