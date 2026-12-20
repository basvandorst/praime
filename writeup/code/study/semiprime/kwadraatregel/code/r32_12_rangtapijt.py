"""32-12 ranglijst-tapijt: rang (1 = koploper) van elke restklasse a mod q in de telling π(x; q, a), tegen log₁₀ x,
voor q = 8, 12, 10; kwadraatklassen warm, niet-kwadraten koel. Chebyshev 1853 (bias tegen de kwadraten),
Rubinstein–Sarnak 1994 (logaritmische dichtheid van de leiding: 99,59 % voor 3 mod 4). Priemen tot 10⁷."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); N = 10_000_000
P = C.priemen(N)
QS = [8, 12, 10]; KL = {q: [a for a in range(1, q) if math.gcd(a, q) == 1] for q in QS}
KW = {q: sorted({(x * x) % q for x in range(1, q) if math.gcd(x, q) == 1}) for q in QS}
XS = [10 ** (2 + 5 * i / 1800) for i in range(1801)]                 # 1800 monsters, log-gelijk verdeeld 10²…10⁷
tel = {q: {a: 0 for a in KL[q]} for q in QS}; RANG = {q: [] for q in QS}; TEL = {q: [] for q in QS}
j = 0
for p in P + [N + 1]:
    while j < len(XS) and XS[j] < p:
        for q in QS:
            orde = sorted(KL[q], key=lambda a: (-tel[q][a], a)); RANG[q].append({a: orde.index(a) + 1 for a in KL[q]}); TEL[q].append(dict(tel[q]))
        j += 1
    for q in QS:
        if p % q in tel[q]: tel[q][p % q] += 1
# metingen (log-maat = aandeel van de monsters)
for q in QS:
    for a in KL[q]:
        lead = sum(1 for r in RANG[q] if r[a] == 1) / len(XS); last = sum(1 for r in RANG[q] if r[a] == len(KL[q])) / len(XS)
        print(f'q={q:2d} a={a:2d} {"kwadraat" if a in KW[q] else "        "}: koploper {lead:.3f}, hekkensluiter {last:.3f}, eindtelling {tel[q][a]}')
    wissel = sum(1 for i in range(1, len(XS)) if [a for a in KL[q] if RANG[q][i][a] == 1] != [a for a in KL[q] if RANG[q][i-1][a] == 1])
    print(f'   leiderswissels in de monsters: {wissel}')
# exacte controle op de priemen zelf: leidt klasse 1 mod 12 ooit (strikt) onder 10⁷? en 1 mod 8?
def ooit_leider(q, a):
    t = {b: 0 for b in KL[q]}; eerste = None; n = 0
    for p in P:
        if p % q in t:
            t[p % q] += 1
            if t[a] > max(t[b] for b in KL[q] if b != a): n += 1; eerste = eerste or p
    return n, eerste
for q, a in ((12, 1), (8, 1), (10, 1), (10, 9), (8, 5), (12, 5)):
    n, e = ooit_leider(q, a); print(f'klasse {a} mod {q} strikt aan kop bij {n} priemen (eerste: {e})  [repo: 1 mod 12 nooit onder 1,4·10¹¹; mod 8 passeert alleen klasse 5]')
WARM = {0: (214, 39, 40), 1: (255, 127, 14)}; KOEL = {0: (31, 119, 180), 1: (44, 160, 44), 2: (120, 90, 170)}
def kleur(q, a):
    if a in KW[q]: return WARM[KW[q].index(a) % 2]
    nk = [b for b in KL[q] if b not in KW[q]]; return KOEL[nk.index(a) % 3]
def band(img, Y0, Y1, q, x0, x1, labels):
    phi = len(KL[q]); A = Paneel(img, 60, Y0, 890, Y1, x0, x1, 0.5, phi + 0.5)
    dx = (XS[1] / XS[0]); lx = [math.log10(x) for x in XS]
    for i in range(len(XS) - 1):
        if lx[i] < x0 - 0.01 or lx[i] > x1: continue
        for a in KL[q]:
            r = RANG[q][i][a]; A.vak(lx[i], phi + 1 - r - 0.4, lx[i + 1] - lx[i] + 0.002, 0.8, kleur(q, a))
    for r in range(1, phi + 1): img.text(14, int(A.px(0, phi + 1 - r)[1]) - 7, str(r), C.ZWART, 2)
    img.text(14, Y0 + 4, str(q), C.ZWART, 3)
    if labels:
        for a in KL[q]:
            r = RANG[q][labels][a]; A.tekst(lx[labels] + 0.02 * (x1 - x0), phi + 1 - r + 0.3, str(a), C.WIT, 4)
    A.rand(); return A
img = C.Img(900, 900)
for i, q in enumerate(QS):
    A = band(img, 20 + i * 290, 20 + i * 290 + 270, q, 2.0, 7.0, 1)
    if i == 2: A.xas(1.0, label=True)
# rood kader op q = 10, log10 x in [2, 3.5]
Paneel(img, 60, 20 + 2 * 290, 890, 20 + 2 * 290 + 270, 2.0, 7.0, 0, 1).kader(2.0, 3.5, 0.0, 1.0)
img.save(C.OUT + '3212_rangtapijt_uit.png')
img = C.Img(900, 900)
for i, q in enumerate(QS):
    i0 = next(k for k, x in enumerate(XS) if math.log10(x) >= 2.02)
    A = band(img, 20 + i * 290, 20 + i * 290 + 270, q, 2.0, 3.5, i0)
    if i == 2: A.xas(0.5, label=True)
    # ingezoomd: telling per klasse als getal bij log10 x = 2.5, 3.0, 3.5
    for lx in (2.5, 3.0, 3.45):
        k = min(range(len(XS)), key=lambda t: abs(math.log10(XS[t]) - lx))
        for a in KL[q]: A.tekst(lx - 0.1, len(KL[q]) + 1 - RANG[q][k][a] - 0.1, str(TEL[q][k][a]), C.WIT, 2)
img.save(C.OUT + '3212_rangtapijt_in.png')
print('tijd', round(time.time() - t0, 1), 's')
