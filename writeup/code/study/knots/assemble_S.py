# DeltaVar_{p0}(c) with per-pair restriction set S = {p0} + {p, p' <= SMALLMAX}.  argv: P0:u ... ; prints prediction (and exact if known).
import sys, math, numpy as np; from kern_S import build_S
SMALLMAX = 13
def primes_upto(P0):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; return Q[Q >= 3].astype(float)
exact = {(2999, 1.5): {3: (-37.9, -63.4), 5: (-44.5, -72.0), 7: (-44.1, -68.2), 11: (-39.8, -63.7)}, (1999, 1.6): {3: (-37.1, -52.3), 5: (-40.5, -55.4), 7: (-43.6, -54.5), 11: (-41.6, -50.8)}}
for arg in sys.argv[1:]:
    P0, u = arg.split(':'); u = float(u); Q = primes_upto(int(P0)); P = int(Q[-1]); M = P ** u
    print('P = %d, u = %.2f (restriction set: p0 and every prime <= %d in the conductor)' % (P, u, SMALLMAX))
    for p0 in (3, 5, 7, 11):
        Qr = Q[Q != p0]; small = Qr[Qr <= SMALLMAX]; big = Qr[Qr > SMALLMAX]
        e_part = 0.0; o_part = 0.0
        def add(pa, pb, S):
            global e_part, o_part
            K = build_S(S); D = np.outer(pa, pb) * p0; m = (D > 0) & (np.outer(pa, np.ones_like(pb)) != np.outer(np.ones_like(pa), pb)); Dm = D[m]
            if len(Dm) == 0: return
            J = np.sqrt(Dm / M); wgt = Dm ** -0.5; same = np.mod(Dm, 4) == 1
            ke = np.where(same, K['Ks'](J), K['Km'](J)); ko = np.where(same, K['Ko4'](J), K['Ko'](J))
            e_part += -2 * (wgt * ke).sum(); o_part += -2 * (wgt * ko).sum()
        add(big, big, (p0,))
        for p in small:
            add(np.array([p]), big, (p0, int(p))); add(big, np.array([p]), (p0, int(p)))
            for q in small:
                if q != p: add(np.array([p]), np.array([q]), (p0, int(p), int(q)))
        ex = exact.get((P, u), {}).get(p0)
        print('   p0 = %2d: DeltaVar class 1 %+.1f, class 3 %+.1f (even %+.1f, odd %+.1f)%s' % (p0, e_part + o_part, e_part - o_part, e_part, o_part, ('   exact %+.1f / %+.1f (even %+.1f, odd %+.1f)' % (ex[0], ex[1], (ex[0] + ex[1]) / 2, (ex[0] - ex[1]) / 2)) if ex else ''), flush=True)
