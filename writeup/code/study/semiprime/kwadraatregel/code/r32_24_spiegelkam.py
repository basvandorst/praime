"""32-24 primoriaal-spiegelkam: voor even 2n het aandeel priemen p < n met 2n - p priem, tegen 2n (tot 10^6 gemeten,
getekend tot 60 000); pieken op veelvouden van 2310 en 30030, de HL-kromme B_q/ln(2n) voor q# | 2n.
In: de kam rond 30030 en de letterlijke spiegeling 30030 - p van de priemen 14515 < p < 15015 (51,6 % voor alle p < 15015).
Telling via groot-getal-convolutie. Puzzel 1204 (praime), Hardy-Littlewood. Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
NMAX = 10 ** 6
def zeef(M):
    s = bytearray([1]) * (M + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(M) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, M + 1, i)))
    return s
Z = zeef(NMAX); pi = [0] * (NMAX + 1); c = 0
for i in range(NMAX + 1): c += Z[i]; pi[i] = c
G = int.from_bytes(b''.join(b'\x00\x01' if Z[i] else b'\x00\x00' for i in range(NMAX // 2, -1, -1)), 'big')
G2 = G * G; B = G2.to_bytes((G2.bit_length() + 7) // 8, 'big'); L = len(B)
def paren(N):
    k = L - 2 * (N + 1); return int.from_bytes(B[k:k + 2], 'big') if k >= 0 else 0
def aandeel(N):                                                # priemen p < N/2 met N - p priem, gedeeld door pi(N/2 - 1)
    n = N // 2; t = pi[n - 1]
    if t == 0: return 0.0
    return (paren(N) - (1 if Z[n] else 0)) / 2 / t
print(f'convolutie klaar {time.time() - t0:.1f} s')
AAND = {N: aandeel(N) for N in range(6, NMAX + 1, 2)}
def Bq(N):                                                     # ∏ q/(q-1) over priemen q met q# | N (primoriaal-boost)
    b = 1.0; m = N
    for q in (2, 3, 5, 7, 11, 13, 17, 19):
        if m % q: break
        b *= q / (q - 1)
    return b
# metingen
print(f'aandeel bij 30030: {AAND[30030]:.4f} ({pi[15014]} priemen < 15015); voorspelling B/ln(30030) = {Bq(30030) / math.log(30030):.4f}')
for N in (2310, 30030, 60060, 510510):
    print(f'  2n = {N}: gemeten {AAND[N]:.4f}, B_q/ln(2n) = {Bq(N) / math.log(N):.4f}')
boven = [N for N, a in AAND.items() if a > 0.5]
print(f'even 2n <= 10^6 met aandeel > 50 %: {len(boven)}, grootste {max(boven)} (n = {max(boven) // 2})')
top = sorted(((a, N) for N, a in AAND.items() if N > 10000), reverse=True)[:8]
print('hoogste aandelen boven 10^4:', [(N, round(a, 3), N % 2310 == 0) for a, N in top])
ORANJE = C.KLEUR[5]; BLAUW = C.KLEUR[13]; GROEN = (40, 150, 60); ROOD = (200, 40, 40); GRIJS = (150, 150, 160)
def kam(A, xa, xb, r_):
    for N in range(max(6, int(xa) // 2 * 2), int(xb) + 1, 2):
        if N not in AAND: continue
        a = AAND[N]; k = 2 if N % 2310 == 0 else (1 if N % 210 == 0 else 0)
        A.stip(N, a, r_ + k, (ROOD if N % 30030 == 0 else ORANJE) if k == 2 else (BLAUW if k == 1 else GRIJS))
    A.lijn(xa, 0.5, xb, 0.5, ROOD, 1)
    for q, qq in ((11, 2310), (13, 30030)):                    # HL-kromme B_q/ln(2n) voor q# | 2n
        xs = [max(xa, 1000) + (xb - max(xa, 1000)) * i / 400 for i in range(401)]
        A.kromme(xs, [Bq(qq) / math.log(x) for x in xs], (255, 170, 120) if q == 11 else (230, 120, 120), 1)
def teken_uit(img):
    A = Paneel(img, 0, 0, 900, 900, 0, 60000, 0.0, 0.75); A.xas(10000); A.yas(0.1); kam(A, 0, 60000, 0.5); A.rand(); return A
def teken_in(img):
    A = Paneel(img, 0, 0, 900, 450, 27000, 33000, 0.15, 0.6); A.xas(1000); A.yas(0.1); kam(A, 27000, 33000, 1.5); A.rand()
    # spiegelstrook: onder p (14515..15015), boven 30030 - p (15015..15515); groen waar beide priem
    S = Paneel(img, 0, 450, 900, 900, 14515, 15015, 0, 1)
    for p in range(14515, 15015):
        if Z[p]:
            q = 30030 - p; ok = Z[q]
            S.lijn(p, 0.08, p, 0.42, GROEN if ok else C.ZWART, 2)
            if ok: S.lijn(p, 0.42, p, 0.58, GROEN, 1); S.lijn(p, 0.58, p, 0.92, GROEN, 2)
    for p in range(14515, 15015):
        q = 30030 - p
        if Z[q] and not Z[p]: S.lijn(p, 0.58, p, 0.92, GRIJS, 2)
    S.lijn(14515, 0.5, 15015, 0.5, ROOD, 1); S.tekst(14520, 0.04, '14515', C.ZWART, 2); S.tekst(14965, 0.04, '15015', C.ZWART, 2)
    S.tekst(14520, 0.99, '15515', C.ZWART, 2); S.tekst(14965, 0.99, '15015', C.ZWART, 2); S.rand()
    return A
img = C.Img(900, 900); A = teken_uit(img); A.kader(27000, 33000, 0.15, 0.6); img.save(C.OUT + '3224_spiegelkam_uit.png')
img = C.Img(900, 900); teken_in(img); img.save(C.OUT + '3224_spiegelkam_in.png')
print('tijd', round(time.time() - t0, 1), 's')
