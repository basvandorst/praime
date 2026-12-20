"""Gedeelde hulp voor de verdiepingsvarianten 31V06–31V10: veldmasker in (a,b), lokale dichtheid, Bernoulli-nulmodel met
dezelfde lokale dichtheid (inhomogeen Poisson op het masker), eenvoudige histogram- en staafpanelen. Zuivere Python."""
import math, random
import r31_common as C
from r31_paneel import Paneel
PUNT = {(r[0], r[1]) for r in C.S}
def veld_ok(a, b, mN=None):
    """Cel kan een lijstgetal dragen: b ≥ 1, p = a−b ≥ 3, m = (a−b)(a+b) ≤ m_N, a+b oneven (p, q oneven)."""
    mN = mN or C.mN
    return b >= 1 and a - b >= 3 and (a + b) % 2 == 1 and (a - b) * (a + b) <= mN
def toegestaan(a, b, mN=None):
    """Bovendien restklassen mod 3 en 5: p en q niet deelbaar door 3 of 5 tenzij er gelijk aan."""
    if not veld_ok(a, b, mN): return False
    p, q = a - b, a + b
    for l in (3, 5):
        if (p % l == 0 and p != l) or (q % l == 0 and q != l): return False
    return True
def lokale_dichtheid(punten, cel, w=10, mN=None):
    """Bezette fractie van de veld-cellen (veld_ok) in het (2w+1)²-venster rond cel; punten = set van (a,b)."""
    a0, b0 = cel; n = k = 0
    for a in range(a0 - w, a0 + w + 1):
        for b in range(b0 - w, b0 + w + 1):
            if veld_ok(a, b, mN):
                n += 1
                if (a, b) in punten: k += 1
    return (k / n if n else 0.0), n
def dichtheidskaart(punten, amax, w=10, mN=None, masker=None):
    """ρ_cel voor alle maskercellen met a ≤ amax (bezette fractie van maskercellen in venster w) via sommatietabellen;
    masker = veld_ok (standaard) of toegestaan (mod 2, 3, 5)."""
    masker = masker or veld_ok
    A = amax + 2 * w + 2
    occ = [[0] * (A + 1) for _ in range(A + 1)]; ok = [[0] * (A + 1) for _ in range(A + 1)]
    for a in range(A + 1):
        for b in range(A + 1):
            v = 1 if masker(a, b, mN) else 0
            o = 1 if v and (a, b) in punten else 0
            occ[a][b] = occ[a - 1][b] + occ[a][b - 1] - occ[a - 1][b - 1] + o if a and b else o
            ok[a][b] = ok[a - 1][b] + ok[a][b - 1] - ok[a - 1][b - 1] + v if a and b else v
    def som(T, a0, b0, a1, b1):
        a0 = max(a0, 0); b0 = max(b0, 0); a1 = min(a1, A); b1 = min(b1, A)
        r = T[a1][b1]
        if a0: r -= T[a0 - 1][b1]
        if b0: r -= T[a1][b0 - 1]
        if a0 and b0: r += T[a0 - 1][b0 - 1]
        return r
    rho = {}
    for a in range(amax + 1):
        for b in range(a + 1):
            if masker(a, b, mN):
                n = som(ok, a - w, b - w, a + w, b + w); k = som(occ, a - w, b - w, a + w, b + w)
                rho[(a, b)] = k / n if n else 0.0
    return rho
def bernoulli_nul(rho, zaad, n_doel=None):
    """Nulmodel: elke veldcel bezet met kans rho[cel] (inhomogeen Poisson op het masker); optioneel herschaald op n_doel punten."""
    rnd = random.Random(zaad); f = 1.0
    if n_doel: f = n_doel / max(1e-9, sum(rho.values()))
    return {c for c, r in rho.items() if rnd.random() < min(1.0, f * r)}
def naaste_buur(punten, cel, kmax=60):
    """Kleinste Euclidische afstand van cel tot een ander punt in de set (ringzoektocht op het rooster)."""
    a0, b0 = cel; best = float('inf')
    for k in range(1, kmax + 1):
        if k * k >= best: break
        for a in range(a0 - k, a0 + k + 1):
            for b in ((b0 - k, b0 + k) if abs(a - a0) < k else range(b0 - k, b0 + k + 1)):
                if (a, b) in punten and (a, b) != cel:
                    d2 = (a - a0) ** 2 + (b - b0) ** 2
                    if d2 < best: best = d2
    return math.sqrt(best)
def gamma_pdf(x, k):
    return 0.0 if x <= 0 else math.exp(k * math.log(k) + (k - 1) * math.log(x) - k * x - math.lgamma(k))
def histogram(waarden, x0, x1, nb):
    h = [0] * nb; dx = (x1 - x0) / nb
    for v in waarden:
        i = int((v - x0) / dx)
        if 0 <= i < nb: h[i] += 1
    n = len(waarden)
    return [c / n / dx for c in h] if n else h       # dichtheid (integraal 1 op het bereik)
def staven(P, dichth, x0, x1, c):
    nb = len(dichth); dx = (x1 - x0) / nb
    for i, d in enumerate(dichth): P.vak(x0 + i * dx + 0.08 * dx, 0, 0.84 * dx, d, c)
def kleurschaal(t):
    """Blauw (t=0) via wit (t=½) naar rood (t=1)."""
    t = max(0.0, min(1.0, t))
    if t < 0.5:
        u = t / 0.5; return (int(40 + 215 * u), int(90 + 165 * u), int(200 + 55 * u))
    u = (t - 0.5) / 0.5; return (255, int(255 - 200 * u), int(255 - 215 * u))
def var_gem(xs):
    n = len(xs); m = sum(xs) / n; v = sum((x - m) ** 2 for x in xs) / (n - 1)
    return v / m if m else float('nan')
