# Class side: N_n(c) for all classes c, distinct values, affine-symmetry orbits. Character side (p > m): S_n(u).
import sys, itertools, cmath, math
from collections import Counter, defaultdict
from lib import *
q = int(sys.argv[1]); nmax = int(sys.argv[2]); mmax = int(sys.argv[3])
irr = irreducibles(q, nmax)
def subst(f, lam, b):     # monic f(x) -> lam^(-n) f(lam x + b)
    n = len(f)-1; r = (0,)
    lin = (lam % q, b % q)
    for coef in f:        # Horner
        r = mul(r, lin, q); r = r[:-1] + ((r[-1] + coef) % q,)
    r = r[len(r)-n-1:]
    inv = pow(r[0], -1, q)
    return tuple(x*inv % q for x in r)
print("CLASS SIDE q=%d: m, n, q^m, distinct N(c), affine orbits, min N, max N, mean" % q)
for m in range(1, mmax+1):
    for n in (nmax-1, nmax):
        if n <= m: continue
        N = Counter(cls(f, m) for f in irr[n])
        allc = list(itertools.product(range(q), repeat=m))
        seen = {}; orbits = 0; consistent = True
        for c in allc:
            if c in seen: continue
            orbits += 1; f = (1,)+c+(0,)*(n-m); orb = set()
            for lam in range(1, q):
                for b in range(q): orb.add(cls(subst(f, lam, b), m))
            for o in orb:
                seen[o] = orbits
                if N[o] != N[c]: consistent = False
        vals = [N[c] for c in allc]
        print(m, n, q**m, len(set(vals)), orbits, min(vals), max(vals), "%.2f" % (sum(vals)/len(vals)), "" if consistent else "ORBIT-INCONSISTENT")
if q > mmax:
    print("CHARACTER SIDE q=%d (p > m): m, q^m, distinct sequences (S_n(u))_{n<=%d}, max |S_n|/q^(n/2) at n=%d (bound m-1)" % (q, nmax, nmax))
    w = cmath.exp(2j*math.pi/q)
    def powersums(f, m):   # Newton: p_k from e_k; f = x^d - e1 x^(d-1) + e2 ...
        d = len(f)-1; e = [1] + [((-1)**k * f[k]) % q if k <= d else 0 for k in range(1, m+1)]
        p = [0]*(m+1)
        for k in range(1, m+1):
            s = sum((-1)**(i-1) * e[i] * p[k-i] for i in range(1, k)) + (-1)**(k-1) * k * e[k]
            p[k] = s % q
        return tuple(p[1:])
    for m in range(1, mmax+1):
        ps = {d: Counter(powersums(f, m) for f in irr[d]) for d in range(1, nmax+1)}
        seqs = set(); mx = 0; inv_ok = True
        for u in itertools.product(range(q), repeat=m):
            seq = []
            for n in range(1, nmax+1):
                S = 0
                for d in range(1, n+1):
                    if n % d: continue
                    for p, cnt in ps[d].items():
                        S += d * cnt * w ** (((n//d) * sum(a*b for a, b in zip(u, p))) % q)
                seq.append((round(S.real, 6), round(S.imag, 6)))
            if any(u): mx = max(mx, abs(complex(*seq[-1])) / q**(nmax/2))
            seqs.add(tuple(seq))
        # inversion check at n = nmax: N-elements F_n(c) from S_n(u) equals direct count over power-sum classes
        print(m, q**m, len(seqs), "%.3f" % mx)
