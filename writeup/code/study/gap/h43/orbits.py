"""AGL(1, F_Q) acting on windows W(c1, c2) = {x^6 + c1 x^5 + c2 x^4 + (free lower part)} over F_Q, Q = 2^r.
Rule (char 2, n = 6): (c1, c2) -> (c1/lam, (a^2 + c1 a + c2)/lam^2).  Orbits counted by brute force and by Burnside;
PP (prime-power count of the window) computed for one representative per orbit and for random windows (r = 4, 5)."""
import sys, random, itertools
from lib29 import pari, weights
r = int(sys.argv[1]); Q = 2**r
g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g**0
gp = [g**i for i in range(r)]
def elem(c):
    e = 0*g; i = 0
    while c:
        if c & 1: e = e + gp[i]
        c >>= 1; i += 1
    return e
E = [elem(c) for c in range(Q)]
idx = {str(E[c]): c for c in range(Q)}
def key(e): return idx[str(e)]
# verify the coefficient rule symbolically on random data
random.seed(1)
for _ in range(20):
    lam = E[random.randrange(1, Q)]; a = E[random.randrange(Q)]
    cs = [E[random.randrange(Q)] for _ in range(6)]
    G = x**6 + sum(cs[i] * x**(5 - i) for i in range(6))
    H = pari.subst(G, 'x', lam * x + a) / lam**6
    assert pari.polcoef(H, 5) == cs[0] / lam
    assert pari.polcoef(H, 4) == (a**2 + cs[0] * a + cs[1]) / lam**2
print('rule (c1,c2) -> (c1/lam, (a^2 + c1 a + c2)/lam^2) verified on 20 random (lam, a, G)')
# orbits by brute force
def act(c1, c2, lam, a): return (key(E[c1] / lam), key((a**2 + E[c1] * a + E[c2]) / lam**2))
orbit_of = {}
orbits = []
for c1 in range(Q):
    for c2 in range(Q):
        if (c1, c2) in orbit_of: continue
        orb = set(); stack = [(c1, c2)]
        while stack:
            p = stack.pop()
            if p in orb: continue
            orb.add(p)
            for lc in range(1, Q):
                for ac in range(Q):
                    q = act(p[0], p[1], E[lc], E[ac])
                    if q not in orb: stack.append(q)
        for p in orb: orbit_of[p] = len(orbits)
        orbits.append(sorted(orb))
print('r', r, 'Q', Q, 'orbits of AGL(1) on (c1, c2):', len(orbits), 'sizes', [len(o) for o in orbits])
# Burnside: (1/|G|) sum_g |Fix g|
G_order = Q * (Q - 1); fix_total = 0
for lc in range(1, Q):
    for ac in range(Q):
        lam, a = E[lc], E[ac]
        fix_total += sum(1 for c1 in range(Q) for c2 in range(Q) if act(c1, c2, lam, a) == (c1, c2))
print('Burnside count:', fix_total // G_order, '(exact division:', fix_total % G_order == 0, ')')
# invariants: c1 == 0 ; else Tr(c2/c1^2)
def tr(e):
    s = e; t = e
    for _ in range(r - 1):
        t = t**2; s = s + t
    return s
inv = {}
for i, orb in enumerate(orbits):
    vals = set()
    for (c1, c2) in orb:
        vals.add('c1=0' if c1 == 0 else 'Tr(c2/c1^2)=' + str(tr(E[c2] / E[c1]**2)))
    inv[i] = vals
print('orbit invariants:', inv)
# PP of a window: count of prime powers among x^6 + c1 x^5 + c2 x^4 + l3 x^3 + l2 x^2 + l1 x + l0
def PP_window(c1, c2, N_also=False):
    PP = N = 0
    head = x**6 + E[c1] * x**5 + E[c2] * x**4
    for l3 in range(Q):
        for l2 in range(Q):
            for l1 in range(Q):
                base = head + E[l3] * x**3 + E[l2] * x**2 + E[l1] * x
                for l0 in range(Q):
                    fa = pari.factor(base + E[l0]); exps = [int(v) for v in fa[1]]
                    if len(exps) == 1: PP += 1
                    if N_also:
                        wy, wz = weights(exps); N += wy - wz
    return (PP, N) if N_also else PP
import time
if r <= 5:
    res = {}
    for i, orb in enumerate(orbits):
        c1, c2 = orb[0]; t = time.time()
        res[i] = PP_window(c1, c2, True)
        print('orbit', i, 'rep', (c1, c2), 'size', len(orb), '(PP, N) =', res[i], f'{time.time()-t:.1f}s', flush=True)
    random.seed(7)
    others = [(random.randrange(Q), random.randrange(Q)) for _ in range(int(sys.argv[2]) if len(sys.argv) > 2 else 6)]
    bad = 0
    for (c1, c2) in others:
        v = PP_window(c1, c2, True); i = orbit_of[(c1, c2)]
        ok = v == res[i]; bad += 0 if ok else 1
        print('window', (c1, c2), 'orbit', i, '(PP, N) =', v, 'matches representative:', ok, flush=True)
    print('mismatches:', bad, '| distinct (PP, N) values over orbits:', len(set(res.values())), 'of', len(orbits), 'orbits')
