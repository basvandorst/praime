#!/usr/bin/env python3
"""
agent_algebra.py -- verificatie van NIEUWE formules/karakteriseringen voor
f(n) = (p+q)/2 bij n = p*q (oneven priemgetallen p<q), ZONDER de priemfactoren
expliciet te gebruiken (wel toegestaan: gcd, floor, mod, tellingen, reeksen, ...).

Alleen standaardbibliotheek. Elke formule wordt gecontroleerd op de 15 testparen
en op alle oneven semipriemen pq met 3<=p<q<200 (of een kleinere n-grens als de
berekening te duur is; de grens staat bij elke uitkomst).
"""
import math, cmath, sys, time
from fractions import Fraction
from math import gcd, isqrt

TEST = [(15,4),(21,5),(39,8),(55,8),(57,11),(33,7),(35,6),(51,10),(65,9),
        (77,9),(85,11),(91,10),(95,12),(115,14),(119,12)]

def primes_below(N):
    s = bytearray([1])*N; s[0]=s[1]=0
    for i in range(2, isqrt(N)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(N) if s[i]]

PR = [p for p in primes_below(200) if p >= 3]
SEMI = sorted((p*q, p, q) for i,p in enumerate(PR) for q in PR[i+1:])
NMAX = SEMI[-1][0]

def fdict():
    return {n:(p+q)//2 for n,p,q in SEMI}
F = fdict()
for n,f in TEST: assert F[n] == f, n

# ---------- hulpfuncties (zonder factoriseren) ----------
def divisors(n):   # via proefdelingen, geeft alle delers (niet de factorisatie)
    return [k for k in range(1, n+1) if n % k == 0]
def sigma_k(n, k=1): return sum(d**k for d in divisors(n))
def phi(n): return sum(1 for k in range(1, n+1) if gcd(k, n) == 1)
def ndiv(n): return sum(1 for k in range(1, n+1) if n % k == 0)
def is_square(x): return x >= 0 and isqrt(x)**2 == x
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def iroot_check(x):  # exacte wortel of None
    r = isqrt(x); return r if r*r == x else None

# ---------- verificatieraamwerk ----------
RESULTS = []   # (naam, tier, ok15, okall, ntested, failures)
def check(name, func, nmax=None, show=True):
    """func(n) -> waarde die gelijk moet zijn aan f(n) (int of float~int)."""
    t0 = time.time()
    fails = []; tested = 0
    for n, p, q in SEMI:
        if nmax is not None and n > nmax: continue
        tested += 1
        try:
            v = func(n)
        except Exception as e:
            v = 'ERR:%s' % e
        ok = False
        if isinstance(v, (int, Fraction)):
            ok = (v == F[n])
        elif isinstance(v, float):
            ok = abs(v - F[n]) < 1e-6
        if not ok: fails.append((n, v))
    ok15 = all(not any(n == fn for fn, _ in fails) for n, _ in TEST if nmax is None or n <= nmax)
    RESULTS.append((name, nmax, ok15, not fails, tested, fails[:5]))
    if show:
        print("%-70s n<=%-6s tested=%-4d 15ok=%s all=%s %s  (%.1fs)" % (
            name[:70], nmax or NMAX, tested, ok15, not fails,
            ("FAILS e.g. %s" % fails[:3]) if fails else "", time.time()-t0))
    return not fails

# ---------- generieke 'past T(n) als polynoom in (n,s)?'-toets ----------
def fit_poly_ns(stat, nmax, basis=("1","n","s","s2","ns","n2")):
    """Zoek exacte rationale coefficienten c zodat stat(n) = sum c_i * basis_i(n,s)
    met s=p+q, voor ALLE semipriemen n<=nmax tegelijk (exacte Gauss-eliminatie op het
    overbepaalde stelsel). Dit is dus geen 'fitten op 5 punten' maar een identiteitstoets:
    bij inconsistentie is er geen zo'n polynoom."""
    def bval(b, n, s):
        return {"1":1,"n":n,"s":s,"s2":s*s,"ns":n*s,"n2":n*n}[b]
    data = [(n, p+q, stat(n)) for n,p,q in SEMI if n <= nmax]
    m = len(basis)
    rows = [[Fraction(bval(b,n,s)) for b in basis] + [Fraction(T)] for n,s,T in data]
    R = len(rows); piv_cols = []; r = 0
    for c in range(m):
        piv = next((i for i in range(r, R) if rows[i][c] != 0), None)
        if piv is None: continue
        rows[r], rows[piv] = rows[piv], rows[r]
        rows[r] = [x / rows[r][c] for x in rows[r]]
        for i in range(R):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]; rows[i] = [a - fac*b for a,b in zip(rows[i], rows[r])]
        piv_cols.append(c); r += 1
    inconsistent = any(all(x == 0 for x in row[:m]) and row[m] != 0 for row in rows)
    if inconsistent: return ("INCONSISTENT", len(data))
    coef = [Fraction(0)]*m
    for i, c in enumerate(piv_cols): coef[c] = rows[i][m]
    return coef, [], len(data)

def report_fit(name, stat, nmax):
    r = fit_poly_ns(stat, nmax)
    basis=("1","n","s","s2","ns","n2")
    if r[0] == "INCONSISTENT":
        print("  FIT %-50s : GEEN polynoom in (n,s) van graad<=2 (n<=%d, %d punten)" % (name, nmax, r[1])); return None
    coef, bad, cnt = r
    expr = " + ".join("%s*%s" % (c, b) for c,b in zip(coef, basis) if c != 0) or "0"
    print("  FIT %-50s : %s   (n<=%d, %d punten, exact)" % (name, expr, nmax, cnt))
    return coef

# =====================================================================
# A. DELERSOMMEN VAN HOGERE ORDE / FLOOR-MACHTEN
# =====================================================================
def f_sigma2(n):            # f = 1/2 * sqrt(sigma_2(n) - (n-1)^2)
    r = iroot_check(sigma_k(n, 2) - (n-1)**2)
    return None if r is None else Fraction(r, 2)
def f_sigma3(n):            # s is de unieke positieve wortel van s^3 - 3n s = sigma_3 - 1 - n^3
    c = sigma_k(n, 3) - 1 - n**3
    for s in range(2, n+2):
        if s**3 - 3*n*s == c: return Fraction(s, 2)
    return None
def f_floor_sq(n):          # f = (sum_k (floor(n/k)^2 - floor((n-1)/k)^2) + 2 - 2n)/4
    S = sum((n//k)**2 - ((n-1)//k)**2 for k in range(1, n+1))
    return Fraction(S + 2 - 2*n, 4)
def f_floor_cube(n):        # sum_k (floor(n/k)^3 - floor((n-1)/k)^3) = 3 sigma_2 - 3 sigma + 4
    S3 = sum((n//k)**3 - ((n-1)//k)**3 for k in range(1, n+1))
    S2 = sum((n//k)**2 - ((n-1)//k)**2 for k in range(1, n+1))   # = 2 sigma - 4
    sig = (S2 + 4)//2; sig2 = (S3 - 4 + 3*sig)//3
    r = iroot_check(sig2 - (n-1)**2)
    return None if r is None else Fraction(r, 2)

# =====================================================================
# B. SOMMEN OVER gcd / lcm / delers-van-gcd (Pillai-achtig)
# =====================================================================
def f_lcm(n):               # L = sum_k k/gcd(k,n) = (s^2 - (n+1)s + n^2 - n + 2)/2 ; s = kleinste wortel
    L = sum(k // gcd(k, n) for k in range(1, n+1))
    D = (n+1)**2 - 4*(n*n - n + 2 - 2*L)
    r = iroot_check(D)
    return None if r is None else Fraction((n+1) - r, 4)
def f_dgcd(n):              # sum_k d(gcd(k,n)) = psi(n) = n + 1 + s
    S = sum(ndiv(gcd(k, n)) for k in range(1, n+1))
    return Fraction(S - n - 1, 2)
def f_mugcd(n):             # #{k: gcd(k,n) squarefree-part..}: sum_k mu(gcd(k,n)) = (p-2)(q-2) = n - 2s + 4
    def mu(m):
        r = 1; k = 2
        while k*k <= m:
            if m % k == 0:
                m //= k
                if m % k == 0: return 0
                r = -r
            k += 1
        return -r if m > 1 else r
    S = sum(mu(gcd(k, n)) for k in range(1, n+1))
    return Fraction(n + 4 - S, 4)
def f_sigma_gcd_const(n):   # controle: sum_k sigma(gcd(k,n)) = 4n (constant, geeft f NIET)
    return sum(sigma_k(gcd(k, n)) for k in range(1, n+1)) == 4*n
def f_gcd_pairs_div(n):     # sum_{a|n, b|n} gcd(a,b) = (p+3)(q+3) = n + 3s + 9  (= #ondergroepen Z_n x Z_n)
    D = divisors(n); S = sum(gcd(a, b) for a in D for b in D)
    return Fraction(S - n - 9, 6)
def f_lcm_pairs_div(n):     # sum_{a|n, b|n} lcm(a,b) = (1+3p)(1+3q) = 9n + 3s + 1
    D = divisors(n); S = sum(a*b//gcd(a, b) for a in D for b in D)
    return Fraction(S - 9*n - 1, 6)
def f_idem_gcd(n):          # sum over idempotenten e (e^2=e mod n) van gcd(e,n) = sigma(n)
    S = sum(gcd(e, n) for e in range(n) if (e*e - e) % n == 0)
    return Fraction(S - n - 1, 2)

# =====================================================================
# C. TELLINGEN IN Z_n (eenheden, congruenties, roosterpunten)
# =====================================================================
def f_halfcount(n):         # f = 1 + #{1<=k<=(n-1)/2 : gcd(k,n)>1}
    return 1 + sum(1 for k in range(1, (n-1)//2 + 1) if gcd(k, n) > 1)
def f_coprime_split(n):     # f = (n+1)/2 - #{(a,b): a+b=n, 0<a<b, gcd(a,b)=1}
    c = sum(1 for a in range(1, (n+1)//2) if gcd(a, n-a) == 1)
    return Fraction(n+1, 2) - c
def f_jacobi_plus(n):       # f = (n+1)/2 - #{1<=k<=n : (k/n) = +1}
    c = sum(1 for k in range(1, n+1) if jacobi(k, n) == 1)
    return Fraction(n+1, 2) - c
def f_unit_succ(n):         # N2 = #{x: gcd(x,n)=gcd(x+1,n)=1} = (p-2)(q-2) -> f = (n+4-N2)/4
    N2 = sum(1 for x in range(n) if gcd(x, n) == 1 and gcd(x+1, n) == 1)
    return Fraction(n + 4 - N2, 4)
def f_unit_succ3(n):        # N3 = #{x: x,x+1,x+2 eenheden} = (p-3)(q-3) -> f = (n+9-N3)/6
    N3 = sum(1 for x in range(n) if gcd(x*(x+1)*(x+2), n) == 1)
    return Fraction(n + 9 - N3, 6)
def f_unit_succ4(n):        # (verwacht te FALEN voor p=3): N4=(p-4)(q-4)?
    N4 = sum(1 for x in range(n) if gcd(x*(x+1)*(x+2)*(x+3), n) == 1)
    return Fraction(n + 16 - N4, 8)
def f_hyperbola(n):         # #{(x,y) in Z_n^2 : x^2 - y^2 = 1} = phi(n)
    c = sum(1 for x in range(n) for y in range(n) if (x*x - y*y - 1) % n == 0)
    return Fraction(n + 1 - c, 2)
def f_xy_eq_xplusy(n):      # #{(x,y): xy = x+y mod n} = phi(n)
    c = sum(1 for x in range(n) for y in range(n) if (x*y - x - y) % n == 0)
    return Fraction(n + 1 - c, 2)
def f_J2(n):                # J_2(n) = #{(x,y): gcd(x,y,n)=1} = (n+1)^2 - s^2
    J = sum(1 for x in range(n) for y in range(n) if gcd(gcd(x, y), n) == 1)
    r = iroot_check((n+1)**2 - J)
    return None if r is None else Fraction(r, 2)
def f_inverse_sum(n):       # sum over eenheden x van (x^{-1} mod n) = n*phi/2
    S = sum(pow(x, -1, n) for x in range(1, n) if gcd(x, n) == 1)
    return Fraction(n + 1 - Fraction(2*S, n), 2)
def f_xyz(n):               # #{(x,y,z): xyz=0 mod n} = 3s^2 - 3(3n+1)s + 9n^2+3n+1  (s = kleinste wortel)
    cnt = 0
    # tel via N(r) = #{(x,y): xy = r}: #{xyz=0} = sum_r N(r) * #{z: rz=0} = sum_r N(r)*gcd(r,n)
    Nr = [0]*n
    for x in range(n):
        for y in range(n): Nr[(x*y) % n] += 1
    cnt = sum(Nr[r]*gcd(r, n) for r in range(n))
    # 3s^2 - 3(3n+1)s + (9n^2+3n+1-cnt) = 0
    a, b, c = 3, -3*(3*n+1), 9*n*n + 3*n + 1 - cnt
    r = iroot_check(b*b - 4*a*c)
    if r is None: return None
    s = Fraction(-b - r, 2*a)
    return s/2
def f_sum4sq(n):            # #{(x,y,z,w): x^2+y^2 = z^2+w^2 mod n} = n (n^2+3n+1 + (n-1)s - s^2); s = grootste wortel die ook s^2-4n kwadraat maakt
    cnt = [0]*n
    for x in range(n):
        for y in range(n): cnt[(x*x+y*y) % n] += 1
    T = sum(c*c for c in cnt)
    assert T % n == 0
    c = T//n - (n*n + 3*n + 1)
    # -s^2 + (n-1)s - c = 0  ->  s^2 - (n-1)s + c = 0 ; wortels s en n-1-s (= phi-2); kies de wortel met s^2-4n kwadraat
    D = (n-1)**2 - 4*c; r = iroot_check(D)
    if r is None: return None
    cands = [Fraction(n-1+r, 2), Fraction(n-1-r, 2)]
    good = sorted({x for x in cands if x.denominator == 1 and is_square(int(x)**2 - 4*n) and x > 0})
    return good[0]/2 if len(good) == 1 else None
def f_gcd2(n):              # sum_k gcd(k,n)^2 = n^2+3n+1+(n-1)s-s^2 ; zelfde wortel-ambiguiteit (s vs phi-2)
    G = sum(gcd(k, n)**2 for k in range(1, n+1))
    c = G - (n*n + 3*n + 1)
    D = (n-1)**2 - 4*c; r = iroot_check(D)
    if r is None: return None
    cands = [Fraction(n-1+r, 2), Fraction(n-1-r, 2)]
    good = sorted({x for x in cands if x.denominator == 1 and x > 0 and is_square(int(x)**2 - 4*n)})
    return good[0]/2 if len(good) == 1 else None

# =====================================================================
# D. MATRIXGROEPEN EN ONDERGROEPEN
# =====================================================================
def prod_table(n):
    N = [0]*n
    for x in range(n):
        for y in range(n): N[(x*y) % n] += 1
    return N
def f_SL2(n):               # |SL_2(Z_n)| = n((n+1)^2 - s^2)
    N = prod_table(n)
    cnt = sum(N[(v+1) % n]*N[v] for v in range(n))     # ad - bc = 1
    assert cnt % n == 0
    r = iroot_check((n+1)**2 - cnt//n)
    return None if r is None else Fraction(r, 2)
def f_GL2(n):               # |GL_2(Z_n)| = n (n+1-s)^2 (n+1+s)  -> unieke s in (0,n+1)
    N = prod_table(n)
    units = [w for w in range(1, n) if gcd(w, n) == 1]
    cnt = sum(N[v]*N[(v+w) % n] for v in range(n) for w in units)
    for s in range(1, n+1):
        if n*(n+1-s)**2*(n+1+s) == cnt: return Fraction(s, 2)
    return None
def f_cyclic_subgroups(n):  # #cyclische ondergroepen van Z_n x Z_n = (p+2)(q+2) = n + 2s + 4
    seen = set()
    for x in range(n):
        for y in range(n):
            g = frozenset(((i*x) % n, (i*y) % n) for i in range(n))
            seen.add(g)
    return Fraction(len(seen) - n - 4, 4)
def f_P1(n):                # #P^1(Z_n) = #{cyclische ondergroepen van orde n in Z_n^2} = psi(n) = n+1+s
    seen = set()
    for x in range(n):
        for y in range(n):
            if gcd(gcd(x, y), n) == 1:
                seen.add(frozenset(((i*x) % n, (i*y) % n) for i in range(n)))
    return Fraction(len(seen) - n - 1, 2)
def f_subgroups_Zn2(n):     # #ondergroepen van Z_n x Z_n via Hermite-normaalvorm = (p+3)(q+3)
    D = divisors(n); cnt = 0
    for a in D:
        for d in D:
            cnt += sum(1 for b in range(a) if ((n//a)*b) % d == 0)
    return Fraction(cnt - n - 9, 6)
def brute_subgroups_Zn2(n):
    seen = set()
    els = [(x, y) for x in range(n) for y in range(n)]
    for u in els:
        for v in els:
            if v < u: continue
            seen.add(frozenset((((i*u[0]+j*v[0]) % n), ((i*u[1]+j*v[1]) % n)) for i in range(n) for j in range(n)))
    return len(seen)
def f_dihedral(n):          # #ondergroepen van D_n = sigma(n) + d(n) = sigma(n) + 4 (brute force)
    # element (i, e): r^i s^e ; (i,e)*(j,f) = (i + (-1)^e j, e^f)
    els = [(i, e) for i in range(n) for e in (0, 1)]
    def mul(a, b): return ((a[0] + (b[0] if a[1] == 0 else -b[0])) % n, a[1] ^ b[1])
    def closure(gens):
        S = {(0, 0)}; frontier = [(0, 0)]
        while frontier:
            new = []
            for x in frontier:
                for g in gens:
                    y = mul(x, g)
                    if y not in S: S.add(y); new.append(y)
            frontier = new
        return frozenset(S)
    seen = set()
    for a in els:
        for b in els:
            if b < a: continue
            seen.add(closure([a, b]))
    return Fraction(len(seen) - 4 - n - 1, 2)

# =====================================================================
# E. RAMANUJAN-SOMMEN / SPECTRUM UNITAIRE CAYLEY-GRAAF / TRIG
# =====================================================================
def ramanujan_sums(n):
    units = [j for j in range(1, n+1) if gcd(j, n) == 1]
    return [round(sum(math.cos(2*math.pi*j*k/n) for j in units)) for k in range(1, n+1)]
def f_ram_sq(n):            # sum_k c_n(k)^2 = n phi(n)
    c = ramanujan_sums(n); S = sum(v*v for v in c)
    return Fraction(n + 1 - Fraction(S, n), 2)
def f_ram_spectrum(n):      # verschillende eigenwaarden van X_n: {phi, 1, 1-p, 1-q}; f = 1 - (som van de 2 negatieve)/2
    vals = sorted(set(ramanujan_sums(n)))
    neg = [v for v in vals if v < 0]
    if len(neg) != 2: return None
    return Fraction(2 - sum(neg), 2)
def f_ram_kweighted(n):     # sum_k k c_n(k) = n phi / 2
    c = ramanujan_sums(n); S = sum((k+1)*v for k, v in enumerate(c))
    return Fraction(n + 1 - Fraction(2*S, n), 2)
def f_csc2(n):              # sum_{gcd(k,n)=1} 1/sin^2(pi k/n) = J_2(n)/3 = ((n+1)^2 - s^2)/3
    S = sum(1/math.sin(math.pi*k/n)**2 for k in range(1, n) if gcd(k, n) == 1)
    return math.sqrt((n+1)**2 - 3*S)/2
def f_cos_sigma(n):         # sigma(n) = sum_{k<=n} sum_{j<=k} cos(2 pi j n / k)  (gcd-vrij, delervrij)
    S = sum(sum(math.cos(2*math.pi*j*n/k) for j in range(1, k+1)) for k in range(1, n+1))
    return (round(S) - n - 1)/2
def f_cyclotomic_degree(n): # graad van Phi_n(x) = phi(n); Phi_n via polynoomdeling x^n-1 / prod_{d|n,d<n} Phi_d
    cache = {}
    def polydiv(a, b):  # a / b exact, coefficientlijsten laag->hoog
        a = a[:]; out = [0]*(len(a)-len(b)+1)
        for i in range(len(out)-1, -1, -1):
            c = a[i+len(b)-1] // b[-1]; out[i] = c
            for j, bj in enumerate(b): a[i+j] -= c*bj
        assert all(x == 0 for x in a), "geen exacte deling"
        return out
    def Phi(m):
        if m in cache: return cache[m]
        poly = [-1] + [0]*(m-1) + [1]
        for d in range(1, m):
            if m % d == 0: poly = polydiv(poly, Phi(d))
        cache[m] = poly; return poly
    return Fraction(n + 1 - (len(Phi(n)) - 1), 2)

# =====================================================================
# F. GENERERENDE FUNCTIES / THETA / RECURSIES (sigma zonder delers)
# =====================================================================
def sigma_pentagonal_table(N):
    """Euler: sigma(n) = sum_{k>=1} (-1)^{k+1} [sigma(n-k(3k-1)/2) + sigma(n-k(3k+1)/2)],
    waarbij een term met argument 0 gelijk is aan n (en negatieve argumenten wegvallen)."""
    sig = [0]*(N+1)
    for n in range(1, N+1):
        tot = 0; k = 1
        while True:
            g1 = k*(3*k-1)//2; g2 = k*(3*k+1)//2
            if g1 > n: break
            sgn = 1 if k % 2 else -1
            for g in (g1, g2):
                if g < n: tot += sgn*sig[n-g]
                elif g == n: tot += sgn*n
            k += 1
        sig[n] = tot
    return sig
def sigma_partition_table(N):
    """n p(n) = sum_{k=1}^n sigma(k) p(n-k)  =>  sigma(n) = n p(n) - sum_{k<n} sigma(k) p(n-k),
    met p(n) de partitiegetallen (zelf via Euler's pentagonale recursie)."""
    P = [1] + [0]*N
    for n in range(1, N+1):
        tot = 0; k = 1
        while True:
            g1 = k*(3*k-1)//2; g2 = k*(3*k+1)//2
            if g1 > n: break
            sgn = 1 if k % 2 else -1
            tot += sgn*P[n-g1]
            if g2 <= n: tot += sgn*P[n-g2]
            k += 1
        P[n] = tot
    sig = [0]*(N+1)
    for n in range(1, N+1):
        sig[n] = n*P[n] - sum(sig[k]*P[n-k] for k in range(1, n))
    return sig, P
def lambert_coeffs(N):
    """[x^n] sum_{k>=1} k x^k/(1-x^k) via machtreeksen (k x^k/(1-x^k) = k x^k + k x^{2k} + ...)."""
    c = [0]*(N+1)
    for k in range(1, N+1):
        for m in range(k, N+1, k): c[m] += k
    return c
def r2_table(N):
    r = [0]*(N+1); B = isqrt(N)+1
    for a in range(-B, B+1):
        for b in range(-B, B+1):
            m = a*a + b*b
            if m <= N: r[m] += 1
    return r
def r4_from_r2(n, r2):      # Jacobi: r_4(n) = 8 sigma(n) voor oneven n
    return sum(r2[m]*r2[n-m] for m in range(n+1))
def r4_brute(n):
    B = isqrt(n); cnt = 0
    for a in range(-B, B+1):
        for b in range(-B, B+1):
            ab = a*a + b*b
            if ab > n: continue
            for c in range(-B, B+1):
                abc = ab + c*c
                if abc > n: continue
                d2 = n - abc
                if is_square(d2): cnt += 1 if d2 == 0 else 2
    return cnt
def t4_table(M):            # aantal geordende 4-tallen driehoeksgetallen (incl. 0) met som m
    tri = [0]*(M+1)
    i = 0
    while i*(i+1)//2 <= M: tri[i*(i+1)//2] = 1; i += 1
    t2 = [sum(tri[a]*tri[m-a] for a in range(m+1)) for m in range(M+1)]
    t4 = [sum(t2[a]*t2[m-a] for a in range(m+1)) for m in range(M+1)]
    return t4
def r8_table(N, r4list):
    return [sum(r4list[m]*r4list[n-m] for m in range(n+1)) for n in range(N+1)]

# =====================================================================
# G. CONSECUTIEVE SOMMEN (trapezium / oneven getallen)
# =====================================================================
def consecutive_reps(n):
    """Alle (k, m): n = m + (m+1) + ... + (m+k-1), m>=1, k>=2."""
    out = []
    k = 2
    while k*(k+1)//2 <= n:
        num = n - k*(k-1)//2
        if num % k == 0: out.append((k, num//k))
        k += 1
    return out
def f_odd_lengths(n):       # voor elke voorstelling met ONEVEN lengte k>=3 geldt (k + n/k)/2 = f
    reps = [(k, m) for k, m in consecutive_reps(n) if k % 2 == 1 and k >= 3]
    if not reps: return None
    vals = {Fraction(k + n//k, 2) for k, m in reps}
    return vals.pop() if len(vals) == 1 else None
def consecutive_odd_reps(n):
    """n = a + (a+2) + ... + (a+2(k-1)), a oneven >= 1, k >= 2."""
    out = []
    k = 2
    while k*k <= n:
        if n % k == 0:
            mid = n//k           # middelste term (k oneven) -> a = mid - (k-1)
            a = mid - (k-1)
            if k % 2 == 1 and a >= 1 and a % 2 == 1: out.append((k, a))
        k += 1
    return out
def f_odd_consec(n):        # unieke niet-triviale voorstelling als som van >=2 opeenvolgende oneven getallen; f = (laatste term + 1)/2
    reps = consecutive_odd_reps(n)
    if len(reps) != 1: return None
    k, a = reps[0]; last = a + 2*(k-1)
    assert sum(range(a, last+1, 2)) == n
    return Fraction(last + 1, 2)

# =====================================================================
# H. KETTINGBREUKEN / PELL (eerlijke test)
# =====================================================================
def cf_sqrt(n):
    """Periodieke kettingbreuk van sqrt(n): geeft lijst van (a_k, P_k, Q_k) over 1 periode."""
    a0 = isqrt(n); P, Q = 0, 1; out = []
    a = a0
    while True:
        P = a*Q - P
        Q = (n - P*P)//Q
        a = (a0 + P)//Q
        out.append((a, P, Q))
        if Q == 1: break
        if len(out) > 100000: break
    return a0, out
def pell_fundamental(n):
    a0, per = cf_sqrt(n)
    # convergenten
    h0, h1 = 1, a0; k0, k1 = 0, 1
    seq = [a for a, _, _ in per]
    i = 0
    while h1*h1 - n*k1*k1 != 1:
        a = seq[i % len(seq)]; i += 1
        h0, h1 = h1, a*h1 + h0; k0, k1 = k1, a*k1 + k0
    return h1, k1

# =====================================================================
# MAIN
# =====================================================================
def run_fits():
    print("\n=== Generieke identiteitstoets: is T(n) een polynoom in (n, s)? (exacte oplossing op 6 punten, test op de rest) ===")
    EXPL = 500
    report_fit("sum_x (x^2 mod n)", lambda n: sum((x*x) % n for x in range(n)), EXPL)
    report_fit("sum_x (x^3 mod n)", lambda n: sum((x**3) % n for x in range(n)), EXPL)
    report_fit("sum_k k*(k/n)  [Jacobi]", lambda n: sum(k*jacobi(k, n) for k in range(1, n+1)), EXPL)
    report_fit("#{(x,y): x^2+y^2=1}", lambda n: sum(1 for x in range(n) for y in range(n) if (x*x+y*y-1) % n == 0), EXPL)
    report_fit("#{(x,y): x^2-y^2=1}", lambda n: sum(1 for x in range(n) for y in range(n) if (x*x-y*y-1) % n == 0), EXPL)
    report_fit("#{x: x^2+1 eenheid}", lambda n: sum(1 for x in range(n) if gcd(x*x+1, n) == 1), EXPL)
    report_fit("#{x: x, x+1 eenheden}", lambda n: sum(1 for x in range(n) if gcd(x*(x+1), n) == 1), EXPL)
    report_fit("sum_k gcd(k,n)^2", lambda n: sum(gcd(k, n)**2 for k in range(1, n+1)), EXPL)
    report_fit("sum_k k/gcd(k,n)", lambda n: sum(k//gcd(k, n) for k in range(1, n+1)), EXPL)
    report_fit("sum_k d(gcd(k,n))", lambda n: sum(ndiv(gcd(k, n)) for k in range(1, n+1)), EXPL)
    report_fit("#{a: a^(n-1)=1}  (Fermat-leugenaars)", lambda n: sum(1 for a in range(1, n) if pow(a, n-1, n) == 1), EXPL)
    report_fit("#{x: x^n = x}", lambda n: sum(1 for x in range(n) if pow(x, n, n) == x), EXPL)
    report_fit("sum_{k<=n} #{x: x^k=1}", lambda n: sum(1 for k in range(1, n+1) for x in range(1, n) if pow(x, k, n) == 1), 150)
    report_fit("#{(x,y): x^2+y^2 eenheid}", lambda n: sum(1 for x in range(n) for y in range(n) if gcd(x*x+y*y, n) == 1), EXPL)
    report_fit("#{(x,y,z,w): x^2+y^2=z^2+w^2}", lambda n: (lambda S: sum(v*v for v in S))([0]*0) if False else
               (lambda cnt: sum(c*c for c in cnt))([sum(1 for x in range(n) for y in range(n) if (x*x+y*y) % n == r) for r in range(n)]), 150)
    report_fit("sum_x (x^{-1} mod n) over eenheden", lambda n: sum(pow(x, -1, n) for x in range(1, n) if gcd(x, n) == 1), EXPL)
    report_fit("spoor vermenigvuldigingstabel sum_i (i^2 mod n)", lambda n: sum((i*i) % n for i in range(n)), EXPL)
    report_fit("#{x: x^2 = -1 mod n}", lambda n: sum(1 for x in range(n) if (x*x+1) % n == 0), EXPL)
    report_fit("multiplicatieve orde van 2 mod n", lambda n: next(k for k in range(1, n) if pow(2, k, n) == 1), EXPL)


def main():
    T0 = time.time()
    FITS_ONLY = "--fits-only" in sys.argv
    print("Semipriemen pq, 3<=p<q<200: %d stuks, grootste n = %d" % (len(SEMI), NMAX))
    FULL = None; MID = 6000; SMALL = 400; TINY = 130
    if FITS_ONLY: return run_fits()
    print("\n=== A. Delersommen hogere orde / floor-machten ===")
    check("A1 f = sqrt(sigma_2(n) - (n-1)^2)/2", f_sigma2, FULL)
    check("A2 s^3 - 3n s = sigma_3(n) - 1 - n^3 (unieke pos. wortel), f=s/2", f_sigma3, MID)
    check("A3 f = (sum_k floor(n/k)^2 - floor((n-1)/k)^2 + 2 - 2n)/4", f_floor_sq, MID)
    check("A4 floor-kubussen -> sigma_2 -> f", f_floor_cube, MID)

    print("\n=== B. gcd/lcm-sommen ===")
    check("B1 L=sum k/gcd(k,n); s = kleinste wortel van s^2-(n+1)s+n^2-n+2-2L", f_lcm, MID)
    check("B2 f = (sum_k d(gcd(k,n)) - n - 1)/2   [= psi(n)]", f_dgcd, MID)
    check("B3 f = (n + 4 - sum_k mu(gcd(k,n)))/4", f_mugcd, MID)
    print("   B0 controle sum_k sigma(gcd(k,n)) = 4n (constante, geen f):",
          all(f_sigma_gcd_const(n) for n,_,_ in SEMI if n <= 2000))
    check("B4 f = (sum_{a|n,b|n} gcd(a,b) - n - 9)/6", f_gcd_pairs_div, FULL)
    check("B5 f = (sum_{a|n,b|n} lcm(a,b) - 9n - 1)/6", f_lcm_pairs_div, FULL)
    check("B6 f = (sum_{e^2=e mod n} gcd(e,n) - n - 1)/2", f_idem_gcd, MID)

    print("\n=== C. Tellingen in Z_n ===")
    check("C1 f = 1 + #{1<=k<=(n-1)/2 : gcd(k,n)>1}", f_halfcount, FULL)
    check("C2 f = (n+1)/2 - #{a+b=n, a<b, gcd(a,b)=1}", f_coprime_split, FULL)
    check("C3 f = (n+1)/2 - #{k<=n : Jacobi (k/n)=+1}", f_jacobi_plus, MID)
    check("C4 f = (n+4 - #{x: x en x+1 eenheden})/4", f_unit_succ, MID)
    check("C5 f = (n+9 - #{x: x,x+1,x+2 eenheden})/6", f_unit_succ3, MID)
    check("C5' (verwacht fout bij p=3) f = (n+16 - #{x..x+3 eenheden})/8", f_unit_succ4, MID)
    check("C6 f = (n+1 - #{(x,y): x^2-y^2=1 mod n})/2", f_hyperbola, SMALL)
    check("C7 f = (n+1 - #{(x,y): xy = x+y mod n})/2", f_xy_eq_xplusy, SMALL)
    check("C8 f = sqrt((n+1)^2 - #{(x,y): gcd(x,y,n)=1})/2   [J_2]", f_J2, SMALL)
    check("C9 f = (n+1 - (2/n) sum_{eenheden} x^{-1} mod n)/2", f_inverse_sum, MID)
    check("C11 #{x^2+y^2=z^2+w^2} = n(n^2+3n+1+(n-1)s-s^2), wortel met s^2-4n kwadraat", f_sum4sq, 200)
    check("B7 sum gcd(k,n)^2 = n^2+3n+1+(n-1)s-s^2, wortel met s^2-4n kwadraat", f_gcd2, MID)
    check("C10 #{(x,y,z): xyz=0} = 3s^2-3(3n+1)s+9n^2+3n+1, s kleinste wortel", f_xyz, SMALL)

    print("\n=== D. Matrixgroepen en ondergroepen ===")
    check("D1 f = sqrt((n+1)^2 - |SL_2(Z_n)|/n)/2", f_SL2, SMALL)
    check("D2 |GL_2(Z_n)| = n(n+1-s)^2(n+1+s)", f_GL2, TINY)
    check("D3 f = (#cyclische ondergroepen Z_n^2 - n - 4)/4", f_cyclic_subgroups, 260)
    check("D4 f = (#P^1(Z_n) - n - 1)/2  [psi(n) als projectieve lijn]", f_P1, 260)
    check("D5 f = (#ondergroepen Z_n x Z_n - n - 9)/6 (HNF-telling)", f_subgroups_Zn2, FULL)
    print("   D5 brute-force controle n=15: #ondergroepen =", brute_subgroups_Zn2(15), "verwacht", (3+3)*(5+3))
    check("D6 f = (#ondergroepen D_n - n - 5)/2 (brute force)", f_dihedral, 60)

    print("\n=== E. Ramanujan-sommen / Cayley-spectrum / trig ===")
    check("E1 f = (n+1 - sum_k c_n(k)^2 / n)/2", f_ram_sq, SMALL)
    check("E2 eigenwaarden X_n: f = 1 - (lambda_neg1 + lambda_neg2)/2", f_ram_spectrum, SMALL)
    check("E3 f = (n+1 - 2 sum_k k c_n(k) / n)/2", f_ram_kweighted, SMALL)
    check("E4 f = sqrt((n+1)^2 - 3 sum_{gcd(k,n)=1} csc^2(pi k/n))/2", f_csc2, MID)
    check("E5 f = (sum_{k<=n} sum_{j<=k} cos(2 pi j n/k) - n - 1)/2", f_cos_sigma, SMALL)
    check("E6 f = (n+1 - deg Phi_n)/2 (cyclotomisch polynoom)", f_cyclotomic_degree, 1500)

    print("\n=== F. Genererende functies / theta / recursies ===")
    N1 = 6000
    sigP = sigma_pentagonal_table(N1)
    check("F1 Euler pentagonale recursie voor sigma -> f", lambda n: Fraction(sigP[n]-n-1, 2), N1)
    sigQ, Ptab = sigma_partition_table(2500)
    check("F2 sigma uit partitiegetallen: n p(n) - sum sigma(k)p(n-k) -> f", lambda n: Fraction(sigQ[n]-n-1, 2), 2500)
    lam = lambert_coeffs(N1)
    check("F3 f = ([x^n] sum k x^k/(1-x^k) - n - 1)/2", lambda n: Fraction(lam[n]-n-1, 2), N1)
    r2 = r2_table(N1)
    check("F4 Jacobi: f = (r_4(n)/8 - n - 1)/2 (r_4 via r_2-convolutie)", lambda n: Fraction(r4_from_r2(n, r2), 16) - Fraction(n+1, 2), N1)
    check("F4' r_4 brute force", lambda n: Fraction(r4_brute(n), 16) - Fraction(n+1, 2), TINY)
    t4 = t4_table(1300)
    check("F5 Legendre: f = (t_4((n-1)/2) - n - 1)/2 (4 driehoeksgetallen)", lambda n: Fraction(t4[(n-1)//2]-n-1, 2), 2600)
    r4l = [r4_from_r2(m, r2) for m in range(1301)]
    r8 = r8_table(1300, r4l)
    def f_r8(n):   # r_8(n) = 16 sigma_3(n) voor oneven n ; s^3 - 3ns = sigma_3 - 1 - n^3
        c = r8[n]//16 - 1 - n**3
        for s in range(2, n+2):
            if s**3 - 3*n*s == c: return Fraction(s, 2)
        return None
    check("F6 r_8(n)=16 sigma_3(n) -> kubische vergelijking -> f", f_r8, 1300)
    print("   r_2 controle: r_2(n)>0 slechts voor", sum(1 for n,_,_ in SEMI if n <= N1 and r2[n] > 0),
          "van", sum(1 for n,_,_ in SEMI if n <= N1), "semipriemen (alleen p,q = 1 mod 4) -> geen f-formule")

    print("\n=== G. Opeenvolgende sommen ===")
    check("G1 oneven lengte k>=3 voorstelling: f = (k + n/k)/2 (alle zulke k)", f_odd_lengths, FULL)
    check("G2 unieke som van >=2 opeenvolgende oneven getallen: f = (laatste+1)/2", f_odd_consec, FULL)
    lens = {}
    for n,p,q in SEMI:
        L = tuple(sorted(k for k,_ in consecutive_reps(n)))
        lens.setdefault(len(L), 0); lens[len(L)] += 1
    print("   aantal niet-triviale voorstellingen als som opeenvolgende gehele getallen:", lens, "(altijd 3)")

    run_fits()

    print("\n=== H. Kettingbreuken van sqrt(n) en Pell (eerlijke statistiek) ===")
    stats = dict(period=[], Q_has_2d=0, Q_has_p_or_q=0, Q_has_s=0, a_has_2f=0, a_has_f=0, P_has_f=0, P_has_d=0, pell_split=0, pell_tested=0)
    for n,p,q in SEMI:
        f = (p+q)//2; d = (q-p)//2
        a0, per = cf_sqrt(n)
        Qs = {Q for _,_,Q in per}; Ps = {P for _,P,_ in per}; As = {a for a,_,_ in per}
        stats['period'].append(len(per))
        stats['Q_has_2d'] += (2*d in Qs); stats['Q_has_p_or_q'] += (p in Qs or q in Qs or 2*p in Qs or 2*q in Qs)
        stats['Q_has_s'] += (2*f in Qs); stats['a_has_2f'] += (2*f in As); stats['a_has_f'] += (f in As)
        stats['P_has_f'] += (f in Ps); stats['P_has_d'] += (d in Ps)
        if n <= 3000:
            x, y = pell_fundamental(n); stats['pell_tested'] += 1
            g1, g2 = gcd(x-1, n), gcd(x+1, n)
            if {g1, g2} == {p, q}: stats['pell_split'] += 1
    N = len(SEMI)
    print("   periode sqrt(n): min %d, max %d, gemiddeld %.1f" % (min(stats['period']), max(stats['period']), sum(stats['period'])/N))
    for k in ('Q_has_2d', 'Q_has_p_or_q', 'Q_has_s', 'a_has_2f', 'a_has_f', 'P_has_f', 'P_has_d'):
        print("   %-14s : %d van %d (%.1f%%)" % (k, stats[k], N, 100*stats[k]/N))
    print("   Pell x^2-ny^2=1: gcd(x-1,n), gcd(x+1,n) = {p,q} in %d van %d gevallen (n<=3000)" % (stats['pell_split'], stats['pell_tested']))
    # kleine voorbeelden
    for n in (15, 21, 39, 55, 57):
        a0, per = cf_sqrt(n)
        print("   sqrt(%d) = [%d; %s]  Q_k=%s  P_k=%s" % (n, a0, ",".join(str(a) for a,_,_ in per), [Q for _,_,Q in per], [P for _,P,_ in per]))

    print("\n=== I. Analytische grenzen en verdeling ===")
    okb = all(math.sqrt(n+1) <= (p+q)/2 <= (n+9)/6 for n,p,q in SEMI)
    eq_hi = sum(1 for n,p,q in SEMI if 6*((p+q)//2) == n+9)
    print("   sqrt(n+1) <= f <= (n+9)/6 voor alle %d: %s ; gelijkheid rechts (p=3) in %d gevallen" % (N, okb, eq_hi))
    print("   f >= ceil(sqrt n) altijd:", all((p+q)//2 >= isqrt(n-1)+1 for n,p,q in SEMI),
          "; f = ceil(sqrt n) in", sum(1 for n,p,q in SEMI if (p+q)//2 == isqrt(n-1)+1), "gevallen",
          "(precies wanneer ceil(sqrt n)^2 - n een kwadraat is:",
          all(((p+q)//2 == isqrt(n-1)+1) == is_square((isqrt(n-1)+1)**2 - n) for n,p,q in SEMI), ")")
    gaps = {}
    for n,p,q in SEMI:
        g = (p+q)//2 - (isqrt(n-1)+1); gaps[g] = gaps.get(g, 0) + 1
    small = sorted(gaps.items())[:8]
    print("   verdeling f - ceil(sqrt n) (eerste waarden):", small, "... max =", max(gaps))
    rat = [(p+q)/2/math.sqrt(n) for n,p,q in SEMI]
    print("   f/sqrt(n): min %.4f, mediaan %.4f, max %.4f" % (min(rat), sorted(rat)[N//2], max(rat)))
    print("   f^2 - n is altijd een kwadraat d^2 met 1 <= d <= (n-9)/6:",
          all(is_square(((p+q)//2)**2 - n) and 1 <= (q-p)//2 <= (n-9)/6 for n,p,q in SEMI))
    print("   f ≡ (n+1)/2 mod 2 en f ≡ 0 mod 3 als n ≡ 2 mod 3 (controle bekende congruenties):",
          all(((p+q)//2 - (n+1)//2) % 2 == 0 for n,p,q in SEMI),
          all((p+q)//2 % 3 == 0 for n,p,q in SEMI if n % 3 == 2))
    # 15 testparen samenvatting
    print("\n=== SAMENVATTING ===")
    good = [r for r in RESULTS if r[3]]; bad = [r for r in RESULTS if not r[3]]
    print("geverifieerd: %d formules; mislukt/afgewezen: %d" % (len(good), len(bad)))
    for r in bad: print("   MISLUKT:", r[0], "voorbeelden:", r[5][:3])
    print("totale tijd %.1fs" % (time.time()-T0))

if __name__ == "__main__":
    main()
