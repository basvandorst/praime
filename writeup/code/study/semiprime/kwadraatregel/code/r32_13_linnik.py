"""32-13 Linnik-kaart: kleinste priem P(a,q) ≡ a (mod q) voor 3 ≤ q ≤ 600, uitgezet als q (y) × a/q (x), kleur P/(q ln² q).
Linnik 1944: P(a,q) ≪ q^L (Xylouris 2011: L ≤ 5); Heath-Brown 1992 vermoedt P ≪ q ln² q; repo: max 2,154 bij q = 461 (P = 37 363).
Rand: a(n)/n voor de kleinste priem ≡ 1 mod n met recordtrap (Ordowski: a(n) < n²)."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); QMAX = 600; NMAX = 2000
P = C.priemen(3_000_000)
Pq = {}                                                          # Pq[q] = dict a -> kleinste priem
for q in range(3, QMAX + 1):
    phi = sum(1 for a in range(1, q) if math.gcd(a, q) == 1); d = {}
    for p in P:
        a = p % q
        if a not in d and math.gcd(a, q) == 1:
            d[a] = p
            if len(d) == phi: break
    Pq[q] = d
norm = lambda q, p: p / (q * math.log(q) ** 2)
top = sorted(((norm(q, p), q, a, p) for q in Pq for a, p in Pq[q].items()), reverse=True)[:5]
print('top-5 P(a,q)/(q ln² q):', [(round(v, 3), q, a, p) for v, q, a, p in top])
boven_q2 = sum(1 for q in Pq for a, p in Pq[q].items() if p >= q * q); tot = sum(len(Pq[q]) for q in Pq)
print(f'cellen {tot}; P ≥ q²: {boven_q2}; gemiddelde P/(q ln² q): {sum(norm(q,p) for q in Pq for p in Pq[q].values())/tot:.3f}; gemiddelde P/(φ(q) ln q): {sum(p/(len(Pq[q])*math.log(q)) for q in Pq for p in Pq[q].values())/tot:.3f}')
# rand: a(n) = kleinste priem ≡ 1 mod n
A1 = {}
for n in range(1, NMAX + 1):
    for p in P:
        if p % n == 1 % n: A1[n] = p; break
rec = []; best = 0
for n in range(1, NMAX + 1):
    if A1[n] / n > best: best = A1[n] / n; rec.append(n)
print('records a(n)/n:', rec, ' [repo: 2, 3, 7, 17, 19, 59, 159, 227, 317, 361, 521, 1637, 1691, 1997]; a(n) < n² voor alle n ≤', NMAX, ':', all(A1[n] < n * n for n in range(2, NMAX + 1)))
# ---------- beeld ----------
def kl(v):                                                        # sequentieel: licht geel → oranje → rood → donker; v = P/(q ln² q), wortelschaal
    t = max(0.0, min(1.0, (v / 2.2) ** 0.4))
    if t < 0.5: f = t / 0.5; return (int(255 - f * 10), int(250 - f * 125), int(220 - f * 200))
    f = (t - 0.5) / 0.5; return (int(245 - f * 120), int(125 - f * 110), int(20 + f * 20))
def kaart(img, X0, Y0, X1, Y1, q0, q1, x0=0.0, x1=1.0, dun=False):
    A = Paneel(img, X0, Y0, X1, Y1, x0, x1, q0 - 0.5, q1 + 0.5)
    for q in range(q0, q1 + 1):
        for a, p in Pq[q].items():
            A.vak(a / q - 0.5 / q, q - 0.5, 1 / q, 1.0, kl(norm(q, p)))
    A.rand(); return A
img = C.Img(900, 900)
A = kaart(img, 50, 20, 650, 890, 3, QMAX); A.yas(100)
for v, q, a, p in top[:3]: A.stip(a / q, q, 6 if q == 461 else 4, (0, 0, 0)); A.stip(a / q, q, 4 if q == 461 else 2, (255, 255, 255))
img.text(int(A.px(22/461, 461)[0]) + 12, int(A.px(22/461, 461)[1]) - 6, '461', C.ZWART, 2)
B = Paneel(img, 680, 20, 890, 890, 0, 2.0, 0, NMAX); B.yas(500, label=False)
for n in range(2, NMAX + 1): B.stip(math.log10(A1[n] / n), n, 0.6, (90, 90, 90))
B.kromme([math.log10(A1[n] / n) for n in rec] , rec, C.KLEUR[3], 2)
for n in rec: B.stip(math.log10(A1[n] / n), n, 3, C.KLEUR[3])
B.kromme([math.log10(n) for n in range(2, NMAX + 1)], list(range(2, NMAX + 1)), (31, 119, 180), 1)   # grens a(n)/n = n
B.xas(1.0, label=False); img.text(682, 876, '1  10  100', C.ZWART, 2); B.rand()
A.kader(0.0, 1.0, 440, 480)
img.save(C.OUT + '3213_linnik_uit.png')
# in: rijen 440…480 als staven: P(a,q)/(q ln² q) tegen a/q, q = 461 groot onderaan
img = C.Img(900, 900)
A = kaart(img, 50, 20, 890, 420, 440, 480); A.yas(10)
Bq = Paneel(img, 50, 440, 890, 890, 0, 1, 0, 2.3); Bq.yas(0.5); Bq.xas(0.1, label=False)
Bq.lijn(0, 1, 1, 1, (120, 120, 120), 1); Bq.lijn(0, 2.154, 1, 2.154, C.KLEUR[3], 1)
for a, p in Pq[461].items(): Bq.lijn(a / 461, 0, a / 461, norm(461, p), kl(norm(461, p)))
amax = max(Pq[461], key=Pq[461].get); Bq.tekst(amax / 461 + 0.01, 2.2, f'{Pq[461][amax]}', C.ZWART, 2); img.text(60, 450, '461', C.ZWART, 3)
Bq.rand(); img.save(C.OUT + '3213_linnik_in.png')
print('q = 461: max P =', Pq[461][amax], 'bij a =', amax, ' genormeerd', round(norm(461, Pq[461][amax]), 3), ' tweede:', sorted(Pq[461].values())[-2])
print('tijd', round(time.time() - t0, 1), 's')
