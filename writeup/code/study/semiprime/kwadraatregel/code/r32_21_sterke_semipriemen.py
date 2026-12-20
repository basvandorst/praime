"""32-21 sterke-semipriemband: elke semipriem n = pq (p <= q) als punt (ln n, u = ln p / ln n), u in (0, 1/2].
De band 1/4 < u <= 1/2 (p <= q < p^3, 'sterke' semipriemen) gekleurd; rechts het u-histogram tegen 1/(u(1-u)).
Meting: #sterke semipriemen <= x gedeeld door pi(x) -> ln 3 (conj-99 van de praime-repo). Zuivere Python."""
import math, time, sys, os, bisect
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
X = 10 ** 6                                                  # punten: semipriemen tot 10^6
def zeef(N):
    s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(N) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, N + 1, i)))
    return s
XM = 10 ** 7                                                 # priemen tot XM/2 volstaan voor q (ook voor x = 10^8: q <= 10^8/p, p > 100)
Z = zeef(XM); P = [i for i in range(2, XM // 2 + 1) if Z[i]]
def pi(y):                                                   # pi(y) voor y <= XM/2 via bisect
    return bisect.bisect_right(P, y)
# punten: alle semipriemen pq <= X met p <= q
PT = []                                                      # (ln n, u)
for p in P:
    if p * p > X: break
    lp = math.log(p); j = bisect.bisect_left(P, p)
    for q in P[j:bisect.bisect_right(P, X // p)]:
        ln_n = lp + math.log(q); PT.append((ln_n, lp / ln_n))
print(f'semipriemen tot {X}: {len(PT)}  ({time.time() - t0:.1f} s)')
# meting: sterke semipriemen (x^(1/4) < p <= x^(1/2), q >= p) tot x, tegen pi(x), voor x = 10^4..10^7
def sterk(x):
    n = 0
    for p in P:
        if p * p > x: break
        if p ** 4 <= x: continue
        n += pi(min(x // p, p ** 3 - 1)) - pi(p - 1)
    return n
def pi_groot(x):                                             # pi(x) via de zeef (tot 10^8: 100 MB bytearray, ~1 s)
    return sum(Z[:x + 1]) if x <= XM else sum(zeef(x))
rij = []
for e in (4, 5, 6, 7, 8):
    x = 10 ** e; s = sterk(x); px = pi_groot(x) if x > XM // 2 else pi(x); rij.append((x, s, px, s / px))
    print(f'x = 10^{e}: sterke semipriemen {s}, pi(x) {px}, verhouding {s / px:.4f}  (ln 3 = {math.log(3):.4f})')
# histogram van u (gelijke bakjes, 50 op (0, 1/2]) tegen 1/(u(1-u)) genormeerd op dezelfde massa
B = 40; H = [0] * B
for ln_n, u in PT: H[min(int(u * 2 * B), B - 1)] += 1
us = [(k + 0.5) / (2 * B) for k in range(B)]; th = [1 / (u * (1 - u)) for u in us]
mass = sum(H[B // 2:]) / sum(th[B // 2:]); th = [t * mass for t in th]   # genormeerd op de band u > 1/4
aandeel_band = sum(H[B // 2:]) / sum(H)
print(f'aandeel punten met u > 1/4: {aandeel_band:.3f}; theorie ln 3 / ln(x^(1/2) ... ) niet constant; u-histogram-max {max(H)}')
BLAUW = C.KLEUR[13]; GRIJS = (165, 165, 175); ORANJE = C.KLEUR[5]; ROOD = (200, 40, 40)
def teken(img, box, r, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 660 if uit else 900, 900, xa, xb, ya, yb)
    A.xas(1 if xb - xa > 3 else 0.1); A.yas(0.05, label=True)
    if uit:      # krommen van vaste p: u = ln p / ln n (onder de punten)
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
            xs = [xa + (xb - xa) * i / 300 for i in range(301)]
            A.kromme(xs, [math.log(p) / x for x in xs], (255, 190, 190), 1)
    for ln_n, u in PT:
        if not A.binnen(ln_n, u): continue
        A.stip(ln_n, u, r, BLAUW if u > 0.25 else GRIJS)
    A.lijn(xa, 0.25, xb, 0.25, ROOD, 2); A.lijn(xa, 0.5, xb, 0.5, ROOD, 1)
    A.rand()
    if uit:      # rechts: u-histogram (liggend) tegen 1/(u(1-u))
        hm = max(H[B // 2:]) * 1.3
        R = Paneel(img, 660, 0, 900, 900, 0, hm, ya, yb)
        for k in range(B):
            u0 = k / (2 * B); R.vak(0, u0, min(H[k], hm), 1 / (2 * B), BLAUW if u0 >= 0.25 else GRIJS)
        R.kromme(th, us, ORANJE, 3); R.lijn(0, 0.25, hm, 0.25, ROOD, 2); R.rand()
    return A
box_uit = (2.0, math.log(X), 0.0, 0.52); box_in = (11.0, 11.5, 0.25, 0.5)
img = C.Img(900, 900); A = teken(img, box_uit, 0.5, True); A.kader(*box_in); img.save(C.OUT + '3221_sterke_semipriemen_uit.png')
img = C.Img(900, 900); teken(img, box_in, 2.5, False); img.save(C.OUT + '3221_sterke_semipriemen_in.png')
print('tijd', round(time.time() - t0, 1), 's')
