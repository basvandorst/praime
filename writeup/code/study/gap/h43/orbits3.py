"""Orbits of AGL(1, F_Q) on three prescribed coefficients (c1, c2, c3), n = 6, char 2:
rule (c1, c2, c3) -> (c1/lam, (a^2 + c1 a + c2)/lam^2, c3/lam^3). Prediction: 2Q + 1 + gcd(3, Q-1) orbits."""
import sys, math
from lib29 import pari
r = int(sys.argv[1]); Q = 2**r
g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x")
gp = [g**i for i in range(r)]
def elem(c):
    e = 0*g; i = 0
    while c:
        if c & 1: e = e + gp[i]
        c >>= 1; i += 1
    return e
E = [elem(c) for c in range(Q)]; idx = {str(E[c]): c for c in range(Q)}
def key(e): return idx[str(e)]
# verify rule for c3
import random; random.seed(3)
for _ in range(10):
    lam = E[random.randrange(1, Q)]; a = E[random.randrange(Q)]; cs = [E[random.randrange(Q)] for _ in range(6)]
    G = x**6 + sum(cs[i] * x**(5 - i) for i in range(6)); H = pari.subst(G, 'x', lam * x + a) / lam**6
    assert pari.polcoef(H, 3) == cs[2] / lam**3
print('rule c3 -> c3/lam^3 verified')
def act(p, lam, a):
    return (key(E[p[0]] / lam), key((a**2 + E[p[0]] * a + E[p[1]]) / lam**2), key(E[p[2]] / lam**3))
seen = set(); n_orb = 0
for c1 in range(Q):
    for c2 in range(Q):
        for c3 in range(Q):
            p = (c1, c2, c3)
            if p in seen: continue
            n_orb += 1; stack = [p]
            while stack:
                u = stack.pop()
                if u in seen: continue
                seen.add(u)
                for lc in range(1, Q):
                    for ac in range(Q):
                        v = act(u, E[lc], E[ac])
                        if v not in seen: stack.append(v)
print('r', r, 'Q', Q, 'orbits on (c1,c2,c3):', n_orb, 'predicted 2Q + 1 + gcd(3, Q-1) =', 2*Q + 1 + math.gcd(3, Q - 1))
