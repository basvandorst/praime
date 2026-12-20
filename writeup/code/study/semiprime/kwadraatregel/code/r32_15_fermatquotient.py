"""32-15 Fermat-quotiëntkaart: q_p(b) = ((b^(p−1) − 1)/p) mod p voor basis b = 2…60 en priem p ≤ 600, kleur = fase q_p(b)/p op
het kleurwiel; nullen (Wieferich-priemen voor basis b, Wieferich 1909) als witte cellen met zwarte ster; p | b grijs.
Eisenstein 1850: q_p(ab) ≡ q_p(a) + q_p(b) (mod p) — rijen b = 4, 8, 16 zijn veelvouden van rij 2."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); BMAX = 60; PMAX = 600
PR = [p for p in C.priemen(PMAX) if p > 2]
def q(b, p): return (pow(b, p - 1, p * p) - 1) // p                 # Fermat-quotiënt mod p (b^(p−1) ≡ 1 + p·q mod p²)
Q = {(b, p): (q(b, p) if b % p else None) for b in range(2, BMAX + 1) for p in PR}
nul = sorted((b, p) for (b, p), v in Q.items() if v == 0)
print(f'Wieferich-paren (b ≤ {BMAX}, 3 ≤ p ≤ {PMAX}, p ∤ b): {len(nul)} →', nul)
print('  repo: basis 3: 11; basis 5: 20771 (>600); basis 7: 5; basis 10: 3, 487; basis 11: 71')
add = all((Q[a * b, p] - Q[a, p] - Q[b, p]) % p == 0 for a in range(2, 8) for b in range(2, 9) if a * b <= BMAX for p in PR if (a * b) % p)
print('additiviteit q_p(ab) ≡ q_p(a) + q_p(b) (mod p) voor alle a < 8, b < 9, ab ≤ 60, p ≤ 600:', add)
# eerlijke meting: aantal nullen tegen verwachting Σ 1/p (q_p(b) "uniform" mod p) voor b ≤ 60 en p ≤ 10⁵
PB = [p for p in C.priemen(100_000) if p > 2]; tel = 0; verw = 0.0; lijst = []
for b in range(2, BMAX + 1):
    for p in PB:
        if b % p == 0: continue
        verw += 1 / p
        if pow(b, p - 1, p * p) == 1: tel += 1; lijst.append((b, p))
print(f'nullen voor b ≤ 60, p ≤ 10⁵: {tel} gevonden, verwacht Σ1/p = {verw:.1f}; voorbeelden:', lijst[:12])
groot = [(b, p) for b, p in lijst if p > 1000]; print(f'  waarvan p > 1000: {len(groot)} →', groot[:20])
# verdelingstest: is q_p(b)/p uniform? Kolmogorov-afstand over alle cellen p ≤ 600
fas = sorted(v / p for (b, p), v in Q.items() if v is not None); n = len(fas)
ks = max(max(abs((i + 1) / n - f), abs(i / n - f)) for i, f in enumerate(fas)); print(f'KS-afstand van q_p(b)/p tot uniform over {n} cellen: {ks:.4f} (√n·KS = {ks*math.sqrt(n):.2f})')
# ---------- beeld ----------
def cel(P, b, i, p, w, h, getal=False):
    """b = basis (x), i = rij-index (y), p = bijbehorende priem voor Q-lookup."""
    v = Q[b, p]
    if v is None: P.vak(b, i, w, h, (200, 200, 200)); return
    if v == 0:
        P.vak(b, i, w, h, (255, 255, 255)); X, Y = P.px(b + w / 2, i + h / 2)
        for d in range(-4, 5): P.put(int(X) + d, int(Y), (0, 0, 0)); P.put(int(X), int(Y) + d, (0, 0, 0)); P.put(int(X) + d, int(Y) + d, (0, 0, 0)); P.put(int(X) + d, int(Y) - d, (0, 0, 0))
        return
    c = C.wiel(v / p); P.vak(b, i, w, h, (int(c[0] * 0.85 + 30), int(c[1] * 0.85 + 30), int(c[2] * 0.85 + 30)))
    if getal and v < 1000: P.tekst(b + 0.1, i + h * 0.7, str(v), (0, 0, 0), 2)
img = C.Img(900, 900)
P = Paneel(img, 60, 20, 890, 880, 2, BMAX + 1, 0, len(PR))
for i, p in enumerate(PR):
    for b in range(2, BMAX + 1): cel(P, b, i, p, 1, 1)
    if i % 10 == 0: img.text(10, int(P.px(2, i + 0.5)[1]) - 5, str(p), C.ZWART, 2)
for b in range(2, BMAX + 1, 4): img.text(int(P.px(b + 0.2, 0)[0]), 884, str(b), C.ZWART, 2)
P.rand(); P.kader(2, 31, 0, 17); img.save(C.OUT + '3215_fermatquotient_uit.png')
img = C.Img(900, 900); PRi = PR[:17]
P = Paneel(img, 60, 20, 890, 880, 2, 31, 0, 17)
for i, p in enumerate(PRi):
    for b in range(2, 31): cel(P, b, i, p, 1, 1, getal=True)
    img.text(10, int(P.px(2, i + 0.5)[1]) - 5, str(p), C.ZWART, 2)
for b in range(2, 31): img.text(int(P.px(b + 0.3, 0)[0]), 884, str(b), C.ZWART, 2)
P.rand(); img.save(C.OUT + '3215_fermatquotient_in.png')
print('tijd', round(time.time() - t0, 1), 's')
