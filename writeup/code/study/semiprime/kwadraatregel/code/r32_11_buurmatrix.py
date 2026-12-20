"""32-11 k-de-buur-matrix: overgangsmatrix van restklassen p_n → p_{n+k} (mod q) voor q = 3, 10, 7, 11 en k = 1…6,
als afwijking van uniform (P·φ(q) − 1). Lemke Oliver–Soundararajan 2016: de diagonaal (herhaling van de klasse) is
uitgehold met een term ~ ln ln x / ln x; voor de k-de buur vult de kuil zich. Priemen tot 10⁷ (bytearray-zeef)."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); N = 10_000_000
P = C.priemen(N); P = [p for p in P if p > 11]                       # klassen zonder de priemen die q delen
QS = [3, 10, 7, 11]; KS = [1, 2, 3, 4, 5, 6]
klassen = {q: [a for a in range(1, q) if math.gcd(a, q) == 1] for q in QS}
M = {}                                                                 # M[q,k][a][b] = relatieve afwijking
diag = {}                                                              # diag[q,k] = aandeel p_{n+k} ≡ p_n
for q in QS:
    res = [p % q for p in P]; idx = {a: i for i, a in enumerate(klassen[q])}; phi = len(klassen[q])
    for k in KS:
        tel = [[0] * phi for _ in range(phi)]
        for a, b in zip(res, res[k:]): tel[idx[a]][idx[b]] += 1
        tot = len(res) - k
        M[q, k] = [[tel[i][j] * phi * phi / tot - 1 for j in range(phi)] for i in range(phi)]
        diag[q, k] = sum(tel[i][i] for i in range(phi)) / tot
        print(f'q={q:2d} k={k}: diagonaal {diag[q,k]:.4f} (uniform {1/phi:.4f}), min afw {min(map(min, M[q,k])):+.3f}, max afw {max(map(max, M[q,k])):+.3f}')
# diagonaalkuil als functie van x: lopend aandeel p_{n+1} ≡ p_n (mod 10)
res10 = [p % 10 for p in P]; kuil = []; same = 0; grens = 10 ** 4
for i in range(1, len(P)):
    same += res10[i] == res10[i - 1]
    if P[i] >= grens: kuil.append((math.log10(P[i]), same / i)); grens *= 10 ** 0.25
print('kuil q=10 k=1 (log10 x, aandeel herhaling):', [(round(x, 2), round(y, 4)) for x, y in kuil[::4]])
# meting: 1→1 bij laatste cijfer en de k-de-buurwet: afwijking van 1/φ voor k = 1…6
tel11 = sum(1 for a, b in zip(res10, res10[1:]) if a == 1 and b == 1); tel1 = res10.count(1)
print(f'laatste cijfer 1→1: {tel11/tel1:.4f} van de rij (uniform 0.25; repo 10⁸: 0.185); (ln ln x/ln x bij x=10⁷: {math.log(math.log(N))/math.log(N):.3f})')
print('k-de-buur: diagonaal·φ(q) voor q=10:', [round(diag[10, k] * 4, 3) for k in KS], ' q=3:', [round(diag[3, k] * 2, 3) for k in KS])
# ---------- beeld ----------
def kleurafw(d, schaal):
    t = max(-1.0, min(1.0, d / schaal))
    if t < 0: f = -t; return (int(255 - f * (255 - 31)), int(255 - f * (255 - 119)), int(255 - f * (255 - 180)))
    f = t; return (int(255 - f * (255 - 214)), int(255 - f * (255 - 39)), int(255 - f * (255 - 40)))
SCH = {3: 0.12, 10: 0.3, 7: 0.3, 11: 0.3}
def matrix(img, X0, Y0, S, q, k, getallen=False):
    phi = len(klassen[q]); c = S / phi; A = Paneel(img, X0, Y0, X0 + S, Y0 + S, 0, phi, 0, phi)
    for i in range(phi):
        for j in range(phi):
            A.vak(j + 0.02, phi - 1 - i + 0.02, 0.96, 0.96, kleurafw(M[q, k][i][j], SCH[q]))
            if getallen:
                A.tekst(j + 0.08, phi - i - 0.12, f'{klassen[q][i]}-{klassen[q][j]}', (70, 70, 70), 2)
                A.tekst(j + 0.08, phi - 1 - i + 0.62, f'{100*(M[q,k][i][j]+1)/phi:.2f}', C.ZWART, 3)
    A.rand(); return A
img = C.Img(900, 900); S = 118; X00 = 70
for r, q in enumerate(QS):
    img.text(8, 40 + r * (S + 18) + S // 2 - 8, str(q), C.ZWART, 3)
    for ci, k in enumerate(KS):
        matrix(img, X00 + ci * (S + 18), 40 + r * (S + 18), S, q, k)
        if r == 0: img.text(X00 + ci * (S + 18) + S // 2 - 6, 14, str(k), C.ZWART, 3)
# onder: kuil-paneel: aandeel herhaling (q=10) tegen log10 x, k = 1 (lopend), plus horizontale lijnen voor k=2…6 eindwaarde
B = Paneel(img, 70, 600, 890, 890, 4.0, 7.0, 0.10, 0.26); B.xas(1.0); B.yas(0.02, label=True)
B.lijn(4.0, 0.25, 7.0, 0.25, (120, 120, 120), 2)
B.kromme([x for x, _ in kuil], [y for _, y in kuil], C.KLEUR[3], 3)
for k in KS[1:]: B.lijn(6.6, diag[10, k], 7.0, diag[10, k], C.KLEUR[13], 2); B.tekst(6.62, diag[10, k] + 0.004, str(k), C.KLEUR[13], 2)
B.rand()
# kuilkromme in ln ln x / ln x: voorspelling (LO-S eerste orde): 1/4 − c·ln ln x/ln x met c gefit op het eindpunt
c = (0.25 - kuil[-1][1]) / (math.log(math.log(10 ** kuil[-1][0])) / math.log(10 ** kuil[-1][0]))
B.kromme([x for x, _ in kuil], [0.25 - c * math.log(math.log(10 ** x)) / math.log(10 ** x) for x, _ in kuil], (150, 150, 150), 1)
print(f'gefitte c in 1/4 − c·ln ln x/ln x: {c:.3f}')
Paneel(img, X00 - 4, 40 + (S + 18) - 4, X00 + S + 4, 40 + (S + 18) + S + 4, 0, 1, 0, 1).kader(0, 1, 0, 1)
img.save(C.OUT + '3211_buurmatrix_uit.png')
img = C.Img(900, 900); matrix(img, 40, 40, 820, 10, 1, getallen=True)
img.text(40, 880, '1 3 7 9', C.ZWART, 3); img.save(C.OUT + '3211_buurmatrix_in.png')
print('tijd', round(time.time() - t0, 1), 's')
