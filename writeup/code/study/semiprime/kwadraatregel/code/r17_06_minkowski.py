"""Ronde 17, idee 6: Minkowski-inproduct tussen rijen. (f,b) met f^2 - b^2 = m als tijdachtige 2-vector met 'massa' sqrt(m)."""
import sys, math, time, itertools
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from r14_common import rijen_pqfb, controle

t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); out.append(s); print(s)

rijen = rijen_pqfb()          # (n, p, q, f, b)
maker = rijen[:5]
ctrl = controle(50)
alle = rijen + [c for c in ctrl if c[0] not in {r[0] for r in rijen}]
P(f"Aantal getallen: {len(alle)} (7 rijen + {len(alle)-7} controles)")

def ip(r, s):  # Minkowski-inproduct
    return r[3]*s[3] - r[4]*s[4]

# 1. Identiteiten
ok1 = ok2 = ok3 = ok3b = 0; n_pairs = 0; n_shared = 0; n_zelfde = 0
for r, s in itertools.combinations(alle, 2):
    n_pairs += 1
    _, p, q, f, b = r; _, p2, q2, f2, b2 = s
    X = ip(r, s)
    if 2*X == p*q2 + p2*q: ok1 += 1
    Y2 = X*X - (p*q)*(p2*q2)
    if 4*Y2 == (p*q2 - p2*q)**2: ok2 += 1
    gem = {p, q} & {p2, q2}
    if gem:
        n_shared += 1
        sp = gem.pop(); rest = sorted(({p, q} | {p2, q2}) - {sp})
        zelfde_rol = (p == p2) or (q == q2)
        if zelfde_rol:
            n_zelfde += 1
            if X == sp * (rest[0] + rest[1]) // 2: ok3 += 1
        else:
            if 2*X == sp*sp + rest[0]*rest[1]: ok3b += 1
P(f"Identiteit 1  ff' - bb' = (pq' + p'q)/2 : {ok1}/{n_pairs} paren")
P(f"Identiteit 2  (ff' - bb')^2 - mm' = ((pq' - p'q)/2)^2 : {ok2}/{n_pairs} paren")
P(f"Identiteit 3  gedeelde priem s in dezelfde rol (p = p' of q = q'): inproduct = s * f(andere twee) : {ok3}/{n_zelfde} paren")
P(f"Identiteit 3' gedeelde priem s in verschillende rol (q = p'): inproduct = (s^2 + p q')/2 : {ok3b}/{n_shared - n_zelfde} paren  (eerste versie van het plan vergat dit onderscheid)")
P("Bewijs: f = (p+q)/2, b = (q-p)/2 geeft ff' - bb' = [(p+q)(p'+q') - (q-p)(q'-p')]/4 = (pq' + p'q)/2; en"
  " ((pq'+p'q)/2)^2 - pqp'q' = ((pq'-p'q)/2)^2 (AM-GM-identiteit). Gedeelde priem p = p': (pq' + pq)/2 = p (q+q')/2; gedeelde priem q = p': (pq' + q^2)/2.")

# 2. Het inproduct als opgeloste hyperbool voor mm'
P("Hyperbool X^2 - Y^2 = mm' met X = ff' - bb', Y = (pq' - p'q)/2: X - Y = p'q en X + Y = pq' (of omgekeerd):")
for r, s in [(maker[0], maker[1]), (maker[0], maker[4]), (maker[2], maker[3])]:
    _, p, q, f, b = r; _, p2, q2, f2, b2 = s
    X = ip(r, s); Y = abs(p*q2 - p2*q)//2
    P(f"  m={p*q}, m'={p2*q2}: X={X}, Y={Y}, X-Y={X-Y} = {min(p*q2,p2*q)}, X+Y={X+Y} = {max(p*q2,p2*q)}  (controle: {(X-Y)*(X+Y) == p*q*p2*q2})")
P("Eerlijk: deze oplossing is precies de ontbinding mm' = (pq')(p'q), opgebouwd uit de al bekende p, q, p', q'; zij levert géén nieuwe informatie over een onopgeloste rij.")

# 3. Gram-matrices
def gram(rs):
    return [[ip(r, s) for s in rs] for r in rs]
def det(M):
    M = [[Fr(x) for x in row] for row in M]; n = len(M); d = Fr(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        if piv is None: return Fr(0)
        if piv != i: M[i], M[piv] = M[piv], M[i]; d = -d
        d *= M[i][i]
        for r in range(i+1, n):
            fac = M[r][i] / M[i][i]
            M[r] = [a - fac*c for a, c in zip(M[r], M[i])]
    return d
def rang(M):
    M = [[Fr(x) for x in row] for row in M]; n = len(M); k = len(M[0]); r = 0
    for c in range(k):
        piv = next((i for i in range(r, n) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(n):
            if i != r and M[i][c] != 0:
                fac = M[i][c] / M[r][c]; M[i] = [a - fac*cc for a, cc in zip(M[i], M[r])]
        r += 1
    return r
def eig_sym_2x2_sign(M):
    # Signatuur via Sylvester: aantal positieve/negatieve eigenwaarden met Jacobi-rotaties (float)
    import copy
    A = [[float(x) for x in row] for row in M]; n = len(A)
    for _ in range(100):
        for p_ in range(n):
            for q_ in range(p_+1, n):
                if abs(A[p_][q_]) < 1e-12: continue
                th = 0.5*math.atan2(2*A[p_][q_], A[q_][q_] - A[p_][p_])
                c, s_ = math.cos(th), math.sin(th)
                for k in range(n):
                    akp, akq = A[k][p_], A[k][q_]
                    A[k][p_] = c*akp - s_*akq; A[k][q_] = s_*akp + c*akq
                for k in range(n):
                    apk, aqk = A[p_][k], A[q_][k]
                    A[p_][k] = c*apk - s_*aqk; A[q_][k] = s_*apk + c*aqk
    ev = sorted(A[i][i] for i in range(n))
    return ev
G5 = gram(maker); G7 = gram(rijen)
P("Gram-matrix (Minkowski) van de 5 makerrijen (f,b) = (4,1),(5,2),(8,5),(9,4),(10,3):")
for row in G5: P("  ", row)
P(f"  determinant {det(G5)}, rang {rang(G5)} (vectoren in R^{{1,1}}: rang <= 2), eigenwaarden ≈ {[round(e,3) for e in eig_sym_2x2_sign(G5)]}")
P(f"Gram 7 rijen: determinant {det(G7)}, rang {rang(G7)}, eigenwaarden ≈ {[round(e,3) for e in eig_sym_2x2_sign(G7)]} -> signatuur (1 positief, 1 negatief, rest 0): de Minkowski-vorm zelf")
P("Diagonaal = m (kwadraat van de 'massa' sqrt(m)); alle buitendiagonale elementen zijn gehele getallen (pq' + p'q)/2 omdat p, q, p', q' oneven zijn.")

# 4. Rapiditeiten
P("Rapiditeit theta = artanh(b/f) = 1/2 ln(q/p):")
th = {}
for n, p, q, f, b in rijen:
    t = 0.5*math.log(q/p); th[n] = t
    assert abs(t - math.atanh(b/f)) < 1e-12
    P(f"  n={n}: theta = {t:.6f}, cosh = f/sqrt(m) = {f/math.sqrt(p*q):.6f}, sinh = b/sqrt(m) = {b/math.sqrt(p*q):.6f}")
P("Verschil theta_i - theta_j = 1/2 ln(q_i p_j / (p_i q_j)); de hyperbolische rotatie (boost) met rapiditeit theta_j - theta_i stuurt (f_i, b_i) naar sqrt(m_i/m_j) * (f_j, b_j):")
for (n1, p1, q1, f1, b1), (n2, p2, q2, f2, b2) in [(maker[0], maker[1]), (maker[0], maker[4]), (maker[1], maker[3])]:
    d = th[n2] - th[n1]; c, s = math.cosh(d), math.sinh(d)
    fb = (c*f1 + s*b1, s*f1 + c*b1); sc = math.sqrt(p1*q1/(p2*q2))
    P(f"  {n1}->{n2}: boost {d:+.6f} geeft ({fb[0]:.6f}, {fb[1]:.6f}) = {sc:.6f} * ({f2}, {b2}) -> controle {abs(fb[0]-sc*f2)<1e-9 and abs(fb[1]-sc*b2)<1e-9}")
P("Bij gedeelde priem is de boost exact: theta(3,7) - theta(3,5) = 1/2 ln(7/5) = theta(5,7) (ronde 4-additiviteit in Lorentz-gedaante); exp(2 theta) = q/p is het fase-r van ronde 15.")
# Lorentz-afstand tussen rijen: |r - s|^2_M = m + m' - 2<r,s> = (f-f')^2 - (b-b')^2
P("Lorentz-'afstand' (f-f')^2 - (b-b')^2 = m + m' - 2<r,s> = (p-p')(q-q') (want f-f' = ((p-p')+(q-q'))/2, b-b' = ((q-q')-(p-p'))/2); controle:")
okd = 0
for r, s in itertools.combinations(alle, 2):
    _, p, q, f, b = r; _, p2, q2, f2, b2 = s
    if (f-f2)**2 - (b-b2)**2 == (p - p2)*(q - q2): okd += 1
P(f"  (f-f')^2 - (b-b')^2 = (p-p')(q-q') : {okd}/{n_pairs}  (dus 0 precies bij p = p' of q = q': een gedeelde priem in dezelfde rol legt de rijen op elkaars lichtkegel; gedeeld in verschillende rol (15 en 115 delen 5, 21 en 91 delen 7) is niet lichtachtig)")
licht = [(r[0], s[0]) for r, s in itertools.combinations(rijen, 2) if (r[3]-s[3])**2 - (r[4]-s[4])**2 == 0]
P("  lichtachtig verbonden rijenparen onder de 7:", licht)
tijd = sum(1 for r, s in itertools.combinations(rijen, 2) if (r[3]-s[3])**2 - (r[4]-s[4])**2 > 0)
P(f"  tijdachtig ((p-p')(q-q')>0, zelfde ordening) {tijd}, ruimteachtig {len(list(itertools.combinations(rijen,2))) - tijd - len(licht)}, lichtachtig {len(licht)} van 21 paren")
P("Nieuw: cross-rijstructuur (inproduct, Gram-matrix, lichtkegel) is een herverpakking van bekende identiteiten; lichtachtig => ggd(sqrt n, sqrt n') > 1 (ronde 15), maar niet omgekeerd (rol-verschil).")
P(f"looptijd {time.time()-t0:.2f} s")
open('../results/r17_06.txt', 'w').write('\n'.join(out) + '\n')
