# Irreducibles in the window {g + s : s in T} of F_p[t], deg g = n in {3,4}, T = F_p or the nonzero squares,
# from complete character sums (point counts of curves), without visiting the p candidates.
import cypari2
from fractions import Fraction
pari = cypari2.Pari(); pari.allocatemem(400*10**6)
NC = {'ell':0,'hyp':0,'maxgenus':0}
def chi(v, p):
    v %= p
    if v == 0: return 0
    return 1 if pow(v, (p-1)//2, p) == 1 else -1
def charsum(P, p, var='a'):
    """sum over a in F_p of chi2(P(a)); P a PARI polynomial with integer coeffs in `var`."""
    Pm = pari(f"Mod(1,{p})") * P
    if Pm == 0: return 0
    d = int(pari.poldegree(Pm))
    lead = int(pari.lift(pari.pollead(Pm)))
    if d == 0: return p*chi(lead, p)
    F = pari.factormod(P, p)
    core = pari(f"Mod({lead},{p})"); Q = pari(f"Mod(1,{p})")
    for i in range(len(F[0])):
        f = F[0][i]; e = int(F[1][i])
        if e % 2: core = core*f
        if e >= 2: Q = Q*f**(e//2)
    dc = int(pari.poldegree(core))
    if dc == 0: s = p*chi(lead, p)
    elif dc == 1: s = 0
    elif dc == 2:
        s = -chi(int(pari.lift(pari.pollead(core))), p)     # squarefree quadratic: sum chi(A x^2+Bx+C) = -chi(A)
    elif dc in (3, 4):                                       # genus 1: Schoof-Elkies-Atkin (PARI ellap), polylog(p)
        cf = [int(pari.lift(pari.polcoef(core, i))) for i in range(dc, -1, -1)]
        if dc == 3:
            c, b, d, e = cf
            E = pari.ellinit([0, b, 0, c*d % p, c*c*e % p], p)   # x -> x/c, y -> y/c
            s = -int(pari.ellap(E))
        else:
            a4, b, c, d, e = cf
            I = (12*a4*e - 3*b*d + c*c) % p; J = (72*a4*c*e + 9*b*c*d - 27*a4*d*d - 27*e*b*b - 2*c**3) % p
            E = pari.ellinit([-27*I % p, -27*J % p], p)          # Jacobian of the quartic
            s = -int(pari.ellap(E)) - chi(a4, p)
        NC['ell'] += 1; NC['maxgenus'] = max(NC['maxgenus'], 1)
    else:
        g = (dc-1)//2
        NC['hyp'] += 1; NC['maxgenus'] = max(NC['maxgenus'], g)
        if p < 20000:
            cp = pari.hyperellcharpoly(core)                    # Frobenius charpoly of y^2 = core (PARI, Kedlaya)
            t = -int(cp[2*g-1])
            inf = 1 if dc % 2 else 1 + chi(int(pari.lift(pari.pollead(core))), p)
            s = (p + 1 - t) - inf - p
        else:                                                   # NAIVE O(p) stand-in for a genus-g point count
            import numpy as np, time
            t0 = time.time()
            cf = [int(pari.lift(pari.polcoef(core, i))) for i in range(dc, -1, -1)]
            a = np.arange(p, dtype=np.int64); v = np.zeros(p, dtype=np.int64)
            for c_ in cf: v = (v*a + c_) % p
            L = np.full(p, -1, dtype=np.int8); L[(a*a) % p] = 1; L[0] = 0
            s = int(L[v].sum(dtype=np.int64)); NC['naive_time'] = NC.get('naive_time', 0) + time.time() - t0
    if int(pari.poldegree(Q)) > 0:                          # points where the removed square vanishes
        for r in pari.polrootsmod(pari.lift(Q), p):
            s -= chi(int(pari.lift(pari.subst(pari.lift(core), var, pari.lift(r)))), p)
    return s
def setup(gc, p):
    """gc = coefficients [c_{n-1},...,c_0] of monic g. Returns PARI objects."""
    n = len(gc)
    g = pari('x')**n
    for i, c in enumerate(gc): g = g + int(c)*pari('x')**(n-1-i)
    D = pari.poldisc(g + pari('s'), 'x')                    # polynomial in s, degree n-1
    ga = pari.subst(g, 'x', 'a')
    q = pari.divrem(g - ga, pari('x') - pari('a'), 'x')[0]   # (g(x)-g(a))/(x-a)
    E = pari.poldisc(q, 'x')                                # disc of the quotient, polynomial in a
    gp = pari.deriv(ga, 'a')
    return g, D, ga, E, gp
def nroots(g, s, p):
    return len(pari.polrootsmod(g + int(s), p))
def weight(n, c, r):
    """indicator of 'irreducible' on unramified s as a function of chi(D) = c and root count r."""
    if n == 3: return Fraction((1 + c)*(3 - r), 6)
    if n == 4: return Fraction((2 - r)*(1 - c), 4)
def count(gc, p, T='all'):
    n = len(gc); g, D, ga, E, gp = setup(gc, p)
    def sums(u):   # u = 0: weight 1 ; u = 1: weight chi(s).  S1..S4 over ALL s (resp. all a)
        if u == 0:
            S1 = p; S2 = charsum(D, p, 's'); S3 = p
            S4 = charsum(E*gp**2, p, 'a')                   # chi(D(-g(a))) = chi(E(a) g'(a)^2)
        else:
            S1 = 0; S2 = charsum(pari('s')*D, p, 's'); S3 = charsum(-ga, p, 'a')
            S4 = charsum(-ga*E*gp**2, p, 'a')
        return S1, S2, S3, S4
    def full(u):
        S1, S2, S3, S4 = sums(u)
        if n == 3: return Fraction(3*S1 + 3*S2 - S3 - S4, 6)        # sum_s u(s)(1+chi D)(3-r)/6
        if n == 4: return Fraction(2*S1 - 2*S2 - S3 + S4, 4)        # sum_s u(s)(2-r)(1-chi D)/4
    def term(s):   # the summand at one s, directly (used only for the O(n) exceptional s)
        c = chi(int(pari.lift(pari.subst(D, 's', int(s)) * pari(f"Mod(1,{p})"))), p)
        return c, weight(n, c, nroots(g, s, p))
    ram = [int(pari.lift(r)) for r in pari.polrootsmod(D, p)]
    if T == 'all':
        tot = full(0) - sum(term(s)[1] for s in ram)
    else:          # nonzero squares: w(s) = (1+chi(s))/2 - [s=0]/2
        tot = (full(0) + full(1))/2
        tot -= sum(term(s)[1]*Fraction(1 + chi(s, p), 2) for s in ram)
        if 0 not in ram: tot -= term(0)[1]/2
    tot = Fraction(tot); assert tot.denominator == 1, tot
    return int(tot)
def enum(gc, p, T='all'):
    g = setup(gc, p)[0]
    if T == 'all': return int(pari(f"sum(s=0,{p}-1,polisirreducible(Mod(1,{p})*({g}+s)))"))
    return int(pari(f"sum(s=1,{p}-1,if(kronecker(s,{p})==1,polisirreducible(Mod(1,{p})*({g}+s)),0))"))
