# Identities, all classes, brute force. Usage: run1.py q nmax
import sys, math, itertools
from collections import defaultdict
from lib_h3 import *
q = int(sys.argv[1]); NMAX = int(sys.argv[2])
irr = irreducibles(q, NMAX)
fails = 0; checks = 0
for n in range(2, NMAX + 1):
    for m in range(1, n):
        ident = tuple([0] * m)
        # per class: irreducibles, prime powers, coprime ordered pairs, all ordered pairs by degree, squares
        Irr = defaultdict(int); PP = defaultdict(int); Sq = defaultdict(int); Two = defaultdict(int)
        for f in monics(q, n):
            c = cls(f, m); ex = factor(f, q, irr)
            if len(ex) == 1 and ex[0] == 1: Irr[c] += 1
            if len(ex) == 1: PP[c] += 1
            if all(e % 2 == 0 for e in ex): Sq[c] += 1
            Two[c] += 2 ** len(ex)
        def D(N, c):  # all ordered pairs (a,b), deg a + deg b = N, class(ab) = c  (classes multiply)
            tot = 0
            for j in range(0, N + 1):
                A = defaultdict(int)
                for a in monics(q, j): A[cls(a, m) if j > 0 else ident] += 1
                B = defaultdict(int)
                for b in monics(q, N - j): B[cls(b, m) if N - j > 0 else ident] += 1
                for ca, na in A.items():
                    cb = gmul(c, ginv(ca, q), q)
                    tot += na * B.get(cb, 0)
            return tot
        def diag(N, c):
            if N % 2: return 0
            return sum(1 for a in monics(q, N // 2) if (gpow(cls(a, m), 2, q) if N > 0 else ident) == c)
        def Uall(N, c):
            d = D(N, c) - diag(N, c); assert d % 2 == 0; return d // 2
        # coprime ordered pairs: P(c) = sum 2^omega  (check directly)
        Pco = defaultdict(int)
        for j in range(0, n + 1):
            for a in monics(q, j):
                for b in monics(q, n - j):
                    # gcd via Euclid
                    x, y = a, b
                    while y:
                        inv = pow(y[-1], -1, q); ym = tuple((v * inv) % q for v in y)
                        x, y = ym, divmod_(x, ym, q)[1]
                    if deg(x) == 0: Pco[cls(mul(a, b, q), m)] += 1
        for c in itertools.product(range(q), repeat=m):
            checks += 1
            if Pco[c] != Two[c]: fails += 1; print("P != sum 2^omega", q, n, m, c)
            if (Pco[c] // 2) % 2 != PP[c] % 2: fails += 1; print("PP parity", q, n, m, c)
            # Moebius: Ucop(c, n) = sum_e mu(e) Uall(c e^-2, n - 2 deg e)
            s = 0
            for de in range(0, n // 2 + 1):
                for e in monics(q, de):
                    me = mu(e, q, irr) if de > 0 else 1
                    if me == 0: continue
                    ce = gmul(c, ginv(gpow(cls(e, m), 2, q), q), q) if de > 0 else c
                    s += me * Uall(n - 2 * de, ce)
            if s != Pco[c] // 2: fails += 1; print("Moebius", q, n, m, c, s, Pco[c] // 2)
            # mod-2 tower: Ucop = sum over tuples (h, r2, r3, ...) of Uall(c h^-2 r2^-4 r3^-8 ..., n - 2deg h - 4 deg r2 - ...)
            # enumerate exponent 2 (h), 4 (r2), 8 (r3) ...
            tt = [0]
            ks = [k for k in range(1, 10) if 2 ** k <= n]
            def rec(i, cc, N):
                if i == len(ks):
                    tt[0] += Uall(N, cc); return
                w = 2 ** ks[i]
                for dr in range(0, N // w + 1):
                    for r in monics(q, dr):
                        cr = gmul(cc, ginv(gpow(cls(r, m), w, q), q), q) if dr > 0 else cc
                        rec(i + 1, cr, N - w * dr)
            rec(0, c, n)
            if tt[0] % 2 != (Pco[c] // 2) % 2: fails += 1; print("tower", q, n, m, c, tt[0], Pco[c] // 2)
            # sum d(f) over class = D(n,c) ≡ #squares mod 2
            if D(n, c) % 2 != Sq[c] % 2: fails += 1; print("D parity vs squares", q, n, m, c)
        print("q=%d n=%d m=%d classes=%d done, fails so far %d" % (q, n, m, q ** m, fails), flush=True)
print("TOTAL checks", checks, "fails", fails)
