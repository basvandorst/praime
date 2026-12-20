"""32-23 Goldbach aan het triviale maximum: r(N)/(pi(N-2) - pi(N/2-1)) tegen even N, kleur = kleinste oneven
priemfactor van N; gelijkheid (verhouding 1) alleen voor 16 waarden, de laatste 210 (Deshouillers-Granville-
Narkiewicz-Pomerance 1993). r(N) voor alle N <= 2*10^5 via een groot-getal-convolutie (kwadraat van een bitmasker).
Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
NMAX = 200000
def zeef(M):
    s = bytearray([1]) * (M + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(M) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, M + 1, i)))
    return s
Z = zeef(NMAX)
pi = [0] * (NMAX + 1); c = 0
for i in range(NMAX + 1):
    c += Z[i]; pi[i] = c
# convolutie: G = sum_p 2^(16p); G^2 heeft op positie N het aantal geordende paren (p, q) met p + q = N  (< 2^16)
G = int.from_bytes(b''.join(b'\x00\x01' if Z[i] else b'\x00\x00' for i in range(NMAX, -1, -1)), 'big')
G2 = G * G; B = G2.to_bytes((G2.bit_length() + 7) // 8, 'big'); L = len(B)
def paren(N):                                             # geordende paren
    k = L - 2 * (N + 1); return int.from_bytes(B[k:k + 2], 'big') if k >= 0 else 0
def r(N):                                                 # ongeordend p <= q
    c = paren(N); return (c + (1 if N % 2 == 0 and Z[N // 2] else 0)) // 2
print(f'convolutie klaar {time.time() - t0:.1f} s; r(100) = {r(100)}, r(210) = {r(210)}')
def grens(N): return pi[N - 2] - pi[N // 2 - 1]
def spf_oneven(N):
    m = N
    while m % 2 == 0: m //= 2
    if m == 1: return 2
    for p in range(3, math.isqrt(m) + 1, 2):
        if m % p == 0: return p
    return m
RATIO = {}; GELIJK = []
for N in range(4, NMAX + 1, 2):
    g = grens(N); rr = r(N)
    if g: RATIO[N] = rr / g
    if rr == g: GELIJK.append(N)
print(f'gelijkheid r(N) = pi(N-2) - pi(N/2-1) voor {len(GELIJK)} even N <= {NMAX}: {GELIJK}')
# wat is de hoogste verhouding na 210, en waar komen de hoge punten vandaan (veelvouden van 3, 15, 105)?
hoog = sorted(((v, N) for N, v in RATIO.items() if N > 210), reverse=True)[:6]
print('hoogste verhoudingen na 210:', [(N, round(v, 3)) for v, N in hoog])
for d in (1, 3, 15, 105):
    vals = [RATIO[N] for N in range(1000, 2001, 2) if N % (2 * d) == 0 and (d == 105 or spf_oneven(N) == {1: None, 3: 3, 15: 3, 105: 3}[d])]
import statistics as st
def gem(sel): return round(st.mean(sel), 3) if sel else None
print('gemiddelde verhouding 1000 < N <= 2000 naar kleinste oneven priemfactor van N:',
      [(p, gem([RATIO[N] for N in range(1002, 2001, 2) if spf_oneven(N) == p])) for p in (3, 5, 7, 11, 13)],
      ' 2-machten:', gem([RATIO[N] for N in range(1002, 2001, 2) if spf_oneven(N) == 2]))
print('gemiddelde verhouding 1000 < N <= 2000 voor 210 | N:', gem([RATIO[N] for N in range(1050, 2001, 210)]), ' voor 30 | N:', gem([RATIO[N] for N in range(1020, 2001, 30)]))
ROOD = (200, 40, 40)
def kl(N):
    p = spf_oneven(N); return C.kleur(p) if p in C.KLEUR else (C.ZWART if p == 2 else C.GRIJS)
def teken(img, box, r_, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 900, 900, xa, xb, ya, yb); A.xas(200 if uit else 20); A.yas(0.1 if uit else 0.1)
    A.lijn(xa, 1, xb, 1, ROOD, 2)
    for N in range(max(4, int(xa) // 2 * 2), int(xb) + 1, 2):
        if N in RATIO: A.stip(N, RATIO[N], r_, kl(N))
    for N in GELIJK:
        if A.binnen(N, 1): A.stip(N, 1, r_ + 2, ROOD); A.tekst(N - (3 if uit else 2.5), 1.06 if (N // 2) % 2 else 1.03, str(N), ROOD, 2)
    A.rand(); return A
box_uit = (0, 2000, 0.0, 1.05); box_in = (0, 250, 0.3, 1.05)
img = C.Img(900, 900); A = teken(img, box_uit, 2.0, True); A.kader(*box_in); img.save(C.OUT + '3223_goldbach_max_uit.png')
img = C.Img(900, 900); teken(img, box_in, 5.0, False); img.save(C.OUT + '3223_goldbach_max_in.png')
print('tijd', round(time.time() - t0, 1), 's')
