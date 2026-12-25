# F_q[t] lab (q prime): irreducibles by product sieve; classes = first m coefficients after the leading 1.
import itertools, sys
def mul(a, b, q):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] = (r[i+j] + x*y) % q
    return tuple(r)
def monics(q, d):
    for t in itertools.product(range(q), repeat=d): yield (1,)+t
def irreducibles(q, nmax):
    red = {d: set() for d in range(1, nmax+1)}
    irr = {}
    for d in range(1, nmax+1):
        irr[d] = [f for f in monics(q, d) if f not in red[d]]
        # products of irreducibles of degree d with all monics of degree e, d+e<=nmax
        for e in range(1, nmax-d+1):
            if e < d: continue          # smallest irreducible factor has degree d: cofactor degree >= d ... keep all e>=1 for safety below
        for e in range(1, nmax-d+1):
            for g in monics(q, e):
                if e < d and g in red.get(e, ()) is False: pass
            tgt = red[d+e]
            for p in irr[d]:
                for g in monics(q, e): tgt.add(mul(p, g, q))
    return irr
def cls(f, m):            # first m coefficients after the leading 1 (zero-padded)
    return tuple((list(f[1:]) + [0]*m)[:m])
def cls_pow(c, e, q):     # class of P^e from class of P: (1 + c1 t + ...)^e mod t^(m+1)
    m = len(c); base = [1]+list(c); r = [1]+[0]*m
    for _ in range(e):
        r = [sum(r[i]*base[k-i] for i in range(k+1)) % q for k in range(m+1)]
    return tuple(r[1:])
