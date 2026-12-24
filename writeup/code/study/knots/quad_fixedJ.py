# Per-quadruple test at fixed J: type 31 quadruples (three primes 1 mod 4, one 3 mod 4, all in [LO, HI]), M = D/J^2; exact class means of sqrt(D) (D/k) vs kernels.
import sys, math, numpy as np; from kern_m import build; from kern_direct import build_odd; from sympy import primerange
LO, HI, NQ = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); Js = [float(x) for x in sys.argv[4:]]
rng = np.random.default_rng(11); K = build(4); KO = build_odd(())
PR = list(primerange(LO, HI)); A = [p for p in PR if p % 4 == 1]; B = [p for p in PR if p % 4 == 3]
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
TAB = {r: leg_tab(r) for r in PR}
quads = set()
while len(quads) < NQ:
    a = tuple(sorted(rng.choice(A, 3, replace=False))); b = int(rng.choice(B)); quads.add(a + (b,))
quads = sorted(quads)
for J in Js:
    c1s = []; c3s = []
    for q in quads:
        D = 1
        for r in q: D *= r
        M = D / J / J; KM = int(7.5 * M) + 1; acc = np.zeros(4); SEG = 4_000_000
        for lo in range(1, KM + 1, SEG):
            hi = min(lo + SEG, KM + 1); k = np.arange(lo, hi, dtype=np.int64); sq = np.ones(len(k), dtype=bool)
            for d in range(2, math.isqrt(hi) + 1): sq[(-lo) % (d * d)::d * d] = False
            k = k[sq & (k % 2 == 1)]; x = k / M; w = x ** 4 * np.exp(-x * x / 2); chi = np.ones(len(k))
            for r in q:
                v = TAB[r][k % r].astype(float)
                if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
                chi *= v
            m1 = k % 4 == 1; acc += [(w[m1] * chi[m1]).sum(), w[m1].sum(), (w[~m1] * chi[~m1]).sum(), w[~m1].sum()]
        c1s.append(acc[0] / acc[1] * math.sqrt(D)); c3s.append(acc[2] / acc[3] * math.sqrt(D))
    c1s = np.array(c1s); c3s = np.array(c3s); ev = (c1s + c3s) / 2; od = (c1s - c3s) / 2
    print('J = %.1f (%d quadruples, primes in [%d, %d]): even mean %+.3f +- %.3f (sd %.3f) vs -K_mix %+.3f | odd mean %+.3f +- %.3f (sd %.3f) vs -K_odd %+.3f' % (J, len(quads), LO, HI, ev.mean(), ev.std() / math.sqrt(len(ev)), ev.std(), -K['Km'](J)[0], od.mean(), od.std() / math.sqrt(len(od)), od.std(), -KO['Ko'](J)[0]), flush=True)
