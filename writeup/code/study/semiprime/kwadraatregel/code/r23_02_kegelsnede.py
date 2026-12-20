"""Ronde 23, idee 2: de kegelsnede door de vijf makerrijen. Door 5 punten in algemene ligging gaat precies een kegelsnede
A x^2 + B xy + C y^2 + D x + E y + F = 0 (nulruimte van de 5x6-matrix). Exact in Fractions voor (f,b), (p,q), (m,f); in floats voor (sqrt m, f) en (ln p, ln q).
Toets rijen 6, 7 en de voorspelde rij (6,1) = 35; vergelijk met toevalsvijftallen uit het veld."""
import sys, math, time, random
sys.path.insert(0, 'code')
from fractions import Fraction as Fr
from r19_common import semipriemen
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
def nulruimte(rows):
    """rows: lijst van 6-vectoren (Fraction of float). Geeft (basis van de nulruimte, rang). Gauss-Jordan."""
    exact = isinstance(rows[0][0], Fr)
    A = [list(r) for r in rows]; n = len(A); k = 6; piv = []; r = 0
    eps = 0 if exact else 1e-9
    for c in range(k):
        best = None
        for i in range(r, n):
            if (abs(A[i][c]) > eps) and (best is None or abs(A[i][c]) > abs(A[best][c])): best = i
        if best is None: continue
        A[r], A[best] = A[best], A[r]
        inv = 1 / A[r][c]; A[r] = [v*inv for v in A[r]]
        for i in range(n):
            if i != r and abs(A[i][c]) > eps:
                fac = A[i][c]; A[i] = [a - fac*b for a, b in zip(A[i], A[r])]
        piv.append(c); r += 1
    free = [c for c in range(k) if c not in piv]
    basis = []
    for fc in free:
        v = [Fr(0) if exact else 0.0]*k; v[fc] = Fr(1) if exact else 1.0
        for i, pc in enumerate(piv): v[pc] = -A[i][fc]
        basis.append(v)
    return basis, r
def kegel(pts):
    rows = [[x*x, x*y, y*y, x, y, (Fr(1) if isinstance(x, Fr) else 1.0)] for x, y in pts]
    basis, rang = nulruimte(rows)
    return basis, rang
def typ(c):
    A, B, C, D, E, F = c
    disc = B*B - 4*A*C
    # determinant van de 3x3 matrix [[A, B/2, D/2],[B/2, C, E/2],[D/2, E/2, F]]
    det = A*(C*F - E*E/4) - (B/2)*((B/2)*F - (E/2)*(D/2)) + (D/2)*((B/2)*(E/2) - C*(D/2))
    exact = isinstance(A, Fr)
    dz = (det == 0) if exact else abs(det) < 1e-9 * max(1, abs(A) + abs(B) + abs(C) + abs(D) + abs(E) + abs(F))**3
    soort = "ontaard (lijnenpaar/dubbele lijn/punt)" if dz else ("ellips" if disc < 0 else "parabool" if disc == 0 else "hyperbool")
    return soort, disc, det
def ev(c, x, y):
    A, B, C, D, E, F = c; return A*x*x + B*x*y + C*y*y + D*x + E*y + F
def rel(c, x, y):
    """relatieve afwijking: |Q(x,y)| / (som van |termen|) -- schaalvrij"""
    A, B, C, D, E, F = c
    s = abs(A*x*x) + abs(B*x*y) + abs(C*y*y) + abs(D*x) + abs(E*y) + abs(F)
    return abs(ev(c, x, y)) / s if s else 0.0
def ontbind_lijnen(c):
    """probeer A x^2 + B xy + C y^2 + D x + E y + F = (a1 x + b1 y + c1)(a2 x + b2 y + c2) over Q (eenvoudige gevallen)."""
    A, B, C, D, E, F = c
    # zoek rationale lijnenparen via de twee lijnen door de ontaarde kegel: los op uit de eigenschap dat de gradient-nulpunt (centrum) op beide lijnen ligt
    # eenvoudiger: test kandidaten (x - x0)(y - y0), (x - x0)(x - x1), (y - y0)(y - y1) en het algemene (a1 x + b1 y + c1)(a2 x + b2 y + c2) met kleine gehele coefficienten
    rng = range(-30, 31)
    for a1 in rng:
        for b1 in rng:
            if a1 == 0 and b1 == 0: continue
            # (a1 x + b1 y + c1)(a2 x + b2 y + c2): A = a1 a2, C = b1 b2, B = a1 b2 + a2 b1
            # kies a2, b2 uit A, C als deelbaar
            cands = []
            if a1 != 0 and A % a1 == 0 if isinstance(A, int) else False: pass
            for a2 in rng:
                for b2 in rng:
                    if a1*a2 != A or b1*b2 != C or a1*b2 + a2*b1 != B: continue
                    # D = a1 c2 + a2 c1, E = b1 c2 + b2 c1, F = c1 c2 -> los c1, c2 op
                    det = a1*b2 - a2*b1
                    if det == 0: continue
                    c2 = Fr(D*b2 - E*a2, det); c1 = Fr(a1*E - b1*D, det)
                    if c1*c2 == F: return (a1, b1, c1), (a2, b2, c2)
    return None
MAKER = [(4, 1), (5, 2), (8, 5), (9, 4), (10, 3)]       # (f, b) van 15, 21, 39, 65, 91
EXTRA = [((14, 9), "rij 6: 115"), ((15, 4), "rij 7: 209"), ((6, 1), "voorspeld: 35")]
def fb_to(co, f, b):
    p, q = f - b, f + b; m = p*q
    if co == 'fb': return (Fr(f), Fr(b))
    if co == 'pq': return (Fr(p), Fr(q))
    if co == 'mf': return (Fr(m), Fr(f))
    if co == 'sqrtm_f': return (math.sqrt(m), float(f))
    if co == 'lnp_lnq': return (math.log(p), math.log(q))
pr("# Ronde 23 idee 2: de unieke kegelsnede door de vijf makerrijen (f, b) = (4,1), (5,2), (8,5), (9,4), (10,3); bekende theorie: 5 punten bepalen een kegelsnede (Pascal/Steiner).")
pr("# Toets: liggen rij 6 (14, 9), rij 7 (15, 4) en de voorspelde rij (6, 1) erop? Maat: relatieve afwijking |Q(x,y)| / som |termen| (0 = exact erop).")
samen = {}
for co, naam in (('fb', '(f, b)'), ('pq', '(p, q)'), ('mf', '(m, f)'), ('sqrtm_f', '(sqrt m, f)'), ('lnp_lnq', '(ln p, ln q)')):
    pts = [fb_to(co, f, b) for f, b in MAKER]
    basis, rang = kegel(pts)
    pr(f"\n=== coordinaten {naam}: rang {rang}, nulruimte dimensie {6 - rang}")
    c = basis[0]
    if isinstance(c[0], Fr):
        # normaliseer tot gehele coefficienten
        from math import lcm
        den = 1
        for v in c: den = lcm(den, v.denominator)
        ci = [int(v*den) for v in c]; g = 0
        for v in ci: g = math.gcd(g, abs(v))
        ci = [v//g for v in ci]
        if ci[0] < 0 or (ci[0] == 0 and (ci[1] < 0 or (ci[1] == 0 and ci[2] < 0))): ci = [-v for v in ci]
        c = [Fr(v) for v in ci]
        pr(f"  {ci[0]} x^2 + {ci[1]} xy + {ci[2]} y^2 + {ci[3]} x + {ci[4]} y + {ci[5]} = 0")
        soort, disc, det = typ(c)
        pr(f"  type: {soort} (B^2 - 4AC = {disc}, det = {det})")
        if det == 0:
            L = ontbind_lijnen(ci)
            if L: pr(f"  ontbinding: ({L[0][0]} x + {L[0][1]} y + {L[0][2]}) ({L[1][0]} x + {L[1][1]} y + {L[1][2]}) = 0")
    else:
        nrm = max(abs(v) for v in c); c = [v/nrm for v in c]
        pr("  " + " + ".join(f"{v:+.6f}{t}" for v, t in zip(c, ("x^2", "xy", "y^2", "x", "y", ""))) + " = 0")
        soort, disc, det = typ(c)
        pr(f"  type: {soort} (B^2 - 4AC = {disc:.3e}, det = {det:.3e})")
    for (f, b), lbl in EXTRA:
        x, y = fb_to(co, f, b); r = rel(c, x, y)
        pr(f"  {lbl:<16} (f,b) = ({f},{b}) -> {naam} = ({float(x):.4f}, {float(y):.4f}): Q = {float(ev(c, x, y)):.4g}, relatief {float(r):.3e} {'EXACT erop' if r == 0 else ''}")
    samen[co] = (c, soort)
# toevalsvijftallen uit het veld: zelfde grootte als de maker (a <= 15), tel ontaarding en hoe vaak een zesde/zevende veldpunt (bijna) op de kegel ligt
S = semipriemen(2000)
veld = [((p+q)//2, (q-p)//2) for m, p, q in S if (p+q)//2 <= 15]
rng = random.Random(23); T = 3000
pr(f"\n=== toevalsvijftallen: {T} trekkingen van 5 verschillende stippen uit de {len(veld)} veldstippen met f <= 15 (zelfde grootte als de maker); in (f, b)")
ont = 0; zesde_exact = 0; zesde_1pct = 0; lijnpaar_pq = 0
for _ in range(T):
    vijf = rng.sample(veld, 5)
    pts = [(Fr(f), Fr(b)) for f, b in vijf]
    basis, rang = kegel(pts)
    if rang < 5: ont += 1; continue
    c = basis[0]; soort, disc, det = typ(c)
    if det == 0: ont += 1
    # ligt een ander veldpunt met f <= 15 erop (exact) / op 1 % na?
    rest = [v for v in veld if v not in vijf]
    ex = sum(1 for f, b in rest if ev(c, Fr(f), Fr(b)) == 0)
    bij = sum(1 for f, b in rest if rel(c, Fr(f), Fr(b)) < Fr(1, 100))
    if ex: zesde_exact += 1
    if bij: zesde_1pct += 1
pr(f"  ontaarde kegelsnede (lijnenpaar): {ont}/{T} = {ont/T:.3f}  (de maker: ontaard, want drie rijen delen p = 3 en drie rijen delen q = 13)")
pr(f"  minstens een ander veldpunt exact op de kegel: {zesde_exact}/{T} = {zesde_exact/T:.3f}; op 1 % na: {zesde_1pct}/{T} = {zesde_1pct/T:.3f}")
# hoe vaak is een vijftal 'maker-achtig': bevat drie punten met gelijke p en drie met gelijke q
mk = 0
for _ in range(T):
    vijf = rng.sample(veld, 5)
    ps = {}; qs = {}
    for f, b in vijf: ps[f-b] = ps.get(f-b, 0) + 1; qs[f+b] = qs.get(f+b, 0) + 1
    if max(ps.values()) >= 3 and max(qs.values()) >= 3: mk += 1
pr(f"  vijftallen met >= 3 gelijke p en >= 3 gelijke q (de makerstructuur): {mk}/{T} = {mk/T:.4f}")
pr("\nLezing: de kegelsnede door de vijf makerrijen is geen kromme maar het lijnenpaar p = 3 en q = 13 (in (f, b): (f - b - 3)(f + b - 13) = 0),")
pr("omdat de maker drie paren met 3 en drie paren met 13 koos (het 12-model van ronde 16/17: alle paren uit {3, 5, 7, 13} behalve 5*7). Rijen 6 en 7 en de voorspelde rij 35 = 5*7")
pr("liggen er niet op (relatief 0,03-0,11); in (m, f) is het lijnenpaar (m - 6f + 9)(m - 26f + 169) = 0, d.w.z. m = 3q en m = 13p. De kegelsnede zegt dus niets over een zesde rij.")
pr("Eerlijk: ontaarding zelf is in dit kleine veld niet zeldzaam (49 % van de toevalsvijftallen, omdat 7 van de 22 stippen p = 3 hebben), en 91 % van de toevalsvijftallen heeft")
pr("een zesde veldpunt op 1 % van zijn kegelsnede: 'een zesde punt op de kegel' is hier geen bewijs van iets. Alleen de dubbele structuur (drie gelijke p en drie gelijke q) is zeldzaam: 1,5 %.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r23_02.txt', 'w').write('\n'.join(out) + '\n')
