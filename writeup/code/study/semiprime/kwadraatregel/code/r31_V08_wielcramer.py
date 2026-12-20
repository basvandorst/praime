"""31V08: wiel-Cramér-nulmodel (Cramér 1936; wiel 210 = 2·3·5·7). Pseudopriemen: 2, 3, 5, 7 echt; elk oneven n ≥ 11 coprime met 210
is pseudopriem met kans c/ln n (c zó dat het verwachte aantal tot m_N = 1830 is, het echte aantal oneven priemen ≤ 15 689).
Veld = alle paren p < q pseudopriem, eerste 3000 op m; 5 zaden. Drie metingen, identiek voor echt en nul: (1) var/gem van tellingen
in niet-overlappende schijven in (a,b) zoals 31-46 (HL-modeldichtheid, c_R per straal), (2) variantie van de genormaliseerde gaten
langs m (lokaal gemiddelde over 50 buren; Poisson 1), (3) naaste-buur-afstand in (a,b) (aandeel √2, ⟨r√ρ⟩; Hertz 0,50)."""
import sys, math, time, random
sys.path.insert(0, 'code')
import r31_common as C, r31_V_common as V
from r31_paneel import Paneel
T0 = time.time(); WIEL = 210; KLEIN = (2, 3, 5, 7)
def pseudopriemen(zaad, wiel=WIEL, klein=KLEIN, lim=None):
    lim = lim or C.mN; rnd = random.Random(zaad)
    kand = [n for n in range(11, lim + 1, 2) if math.gcd(n, wiel) == 1]
    c = (len(C.PR) - (len(klein) - 1)) / sum(1 / math.log(n) for n in kand)     # kalibratie op 1830 oneven priemen tot m_N
    return [p for p in klein if p > 2] + [n for n in kand if rnd.random() < c / math.log(n)], c
def veld_van(pr, N=3000):
    ps = set(pr); lst = []
    for i, p in enumerate(pr):
        if p * p > 4 * C.mN: break
        for q in pr[i + 1:]:
            if p * q > 2 * C.mN: break
            lst.append((p * q, p, q))
    lst.sort(); lst = lst[:N]
    return [((p + q) // 2, (q - p) // 2, m, p, q) for m, p, q in lst]
# --- (1) schijven zoals 31-46 ---
C2 = 0.6601618158
def hl(b):
    f = 2 * C2; n = b
    while n % 2 == 0: n //= 2
    while n > 1:
        p = C.spf[n]; f *= (p - 1) / (p - 2)
        while n % p == 0: n //= p
    return f
def dicht(a, b, mN):
    p, q = a - b, a + b
    if b < 1 or (a + b) % 2 == 0 or p < 3 or p * q > mN: return 0.0
    return 2 * hl(b) / (math.log(p) * math.log(q))
def schijven(S):
    PUNT = {(r[0], r[1]) for r in S}; mN = S[-1][2]; uit = []
    for R in (3, 4, 5, 6, 8, 10, 12, 14):
        mid = [(a0, b0) for b0 in range(R + 1, 125, 2 * R + 1) for a0 in range(b0 + R + 3, 126 - R, 2 * R + 1)]
        tt = []
        for a0, b0 in mid:
            n = 0; e = 0.0
            for a in range(a0 - R, a0 + R + 1):
                for b in range(b0 - R, b0 + R + 1):
                    if (a - a0) ** 2 + (b - b0) ** 2 <= R * R:
                        if (a, b) in PUNT: n += 1
                        e += dicht(a, b, mN)
            tt.append((n, e))
        cR = sum(t[0] for t in tt) / sum(t[1] for t in tt); f = [t[0] - cR * t[1] for t in tt]
        var = sum(x * x for x in f) / (len(f) - 1); Em = cR * sum(t[1] for t in tt) / len(tt)
        uit.append((R, len(mid), var / Em))
    return uit
# --- (2) gaten langs m, genormaliseerd op het lokale gemiddelde (50 buren) ---
def gaten_var(ms, K=50):
    g = [ms[i + 1] - ms[i] for i in range(len(ms) - 1)]; u = []
    for i in range(len(g)):
        lo, hi = max(0, i - K // 2), min(len(g), i + K // 2 + 1); u.append(g[i] / (sum(g[lo:hi]) / (hi - lo)))
    m = sum(u) / len(u); return sum((x - m) ** 2 for x in u) / (len(u) - 1), g
# --- (3) naaste buur in (a,b) ---
def nn(S, AM=300):
    PUNT = {(r[0], r[1]) for r in S}; rho = V.dichtheidskaart(PUNT, AM, 10, mN=S[-1][2]); rs = []; k2 = 0; n = 0
    for c in PUNT:
        if c[0] > AM - 15 or rho.get(c, 0) <= 0: continue
        r = V.naaste_buur(PUNT, c); rs.append(r * math.sqrt(rho[c] / 2)); n += 1; k2 += (r < 1.5)
    return sum(rs) / len(rs), k2 / n
def meet(S, naam):
    sch = schijven(S); vg, g = gaten_var([r[2] for r in S]); rnn, f2 = nn(S)
    gem = sum(v for _, _, v in sch) / len(sch)
    print(f'{naam}: m_N = {S[-1][2]}, p-rijen: ' + ' '.join(f'{p}:{sum(1 for r in S if r[3] == p)}' for p in sorted({r[3] for r in S})[:5]) +
          f' | schijven var/gem per R {" ".join(f"{v:.2f}" for _, _, v in sch)} → gem {gem:.2f} | gaten langs m: var(u) = {vg:.3f} | NN: ⟨r√ρ⟩ = {rnn:.3f}, aandeel √2 = {f2:.3f}')
    return gem, vg, rnn, f2, sch, g
echt = meet(C.S, 'echt ')
nul = []
for z in range(5):
    pr, c = pseudopriemen(808 + z); S0 = veld_van(pr)
    nul.append((S0, meet(S0, f'nul{z} ')))
    if z == 0: print(f'   (c = {c:.3f}: kans c/ln n per wielcel; {len(pr)} pseudopriemen tot m_N, echt {len(C.PR)})')
def gem_sd(xs):
    m = sum(xs) / len(xs); return m, math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))
for i, naam in ((0, 'schijven var/gem'), (1, 'gaten var(u)'), (2, 'NN ⟨r√ρ⟩'), (3, 'NN aandeel √2')):
    m, sd = gem_sd([r[1][i] for r in nul]); print(f'{naam}: echt {echt[i]:.3f}, wiel-Cramér {m:.3f} ± {sd:.3f}')
# dezelfde meting voor de echte priemen zonder 2D: alleen de m-ordening — en voor het wiel 2310 als controle
pr11, c11 = pseudopriemen(900, 2310, (2, 3, 5, 7, 11)); S11 = veld_van(pr11); r11 = meet(S11, 'wiel2310')
# ---------- beelden ----------
S0 = nul[0][0]; M0, M1 = 5000, 5600
def hyperbool(P, m, c):
    xs = []; ys = []
    for i in range(0, 400):
        b = i * 0.3; a = math.sqrt(m + b * b)
        if a > 165: break
        xs.append(a); ys.append(b)
    P.kromme(xs, ys, c)
def veldpaneel(img, X0, S, titel):
    P = Paneel(img, X0, 0, X0 + 450, 560, 0, 165, 0, 125)
    for a, b, m, p, q in S:
        if a <= 165: P.stip(a, b, 1.6, C.kleur(p))
    hyperbool(P, M0, (200, 40, 40)); hyperbool(P, M1, (200, 40, 40)); P.rand(); P.tekstpx(6, 6, titel, C.ZWART, 3)
def uit():
    img = C.Img(900, 900, C.WIT)
    veldpaneel(img, 0, C.S, '1'); veldpaneel(img, 450, S0, '2')
    # staafdiagram: drie maten, echt (zwart) tegen vijf zaden (rood) en Poisson-referentie (grijs lijn)
    P = Paneel(img, 60, 600, 890, 880, 0, 3.0, 0, 1.4)
    P.yas(0.5); P.lijn(0, 1, 3, 1, (150, 150, 150), 1)
    for i, (x0, ref) in enumerate(((0.1, 1.0), (1.1, 1.0), (2.1, 0.5))):
        w = 0.1; P.vak(x0, 0, w, echt[i], C.ZWART)
        for z, (_, r) in enumerate(nul): P.vak(x0 + 0.15 + 0.12 * z, 0, w, r[i], (214, 39, 40))
        if i == 2: P.lijn(x0, 0.5, x0 + 0.8, 0.5, (150, 150, 150), 1)
    for x, t in ((0.2, '1'), (1.2, '2'), (2.2, '3')): P.tekst(x + 0.25, 1.36, t, C.ZWART, 3)
    P.rand(); img.save(C.OUT + '31V08_wielcramer_uit.png')
def inn():
    img = C.Img(900, 900, C.WIT)
    # boven: streepjes langs m ∈ [5000, 5600] voor echt (zwart) en de vijf nulvelden (rood); priemen eronder grijs
    P = Paneel(img, 20, 20, 880, 420, M0, M1, 0, 7)
    for m, p, q in ((r[2], r[3], r[4]) for r in C.S):
        if M0 <= m <= M1: P.lijn(m, 6.1, m, 6.9, C.kleur(p), 2)
    for z, (Sz, _) in enumerate(nul):
        for r in Sz:
            if M0 <= r[2] <= M1: P.lijn(r[2], 5.1 - z, r[2], 5.9 - z, (214, 39, 40), 2)
    for p in C.PR:
        if M0 <= p <= M1: P.lijn(p, 0.1, p, 0.9, (150, 150, 150), 1)
    P.xas(100, k=2); P.rand()
    # onder: verdeling van de gaten g = 2, 4, 6, … (echt staven, nul rode trap, geometrisch = Poisson op even posities zwart)
    H = Paneel(img, 60, 460, 880, 880, 0, 42, 0, 0.42)
    g = echt[5]; n = len(g); fe = [sum(1 for x in g if x == k) / n for k in range(0, 42, 2)]
    gn = [x for (_, r) in nul for x in r[5]]; fn = [sum(1 for x in gn if x == k) / len(gn) for k in range(0, 42, 2)]
    for i in range(1, 21): H.vak(2 * i - 0.8, 0, 1.6, fe[i], (150, 190, 230))
    H.trap([2 * i - 1 for i in range(1, 22)], fn[1:] + [0], (214, 39, 40), 2)
    rho = 2 / (sum(g) / n)
    for i in range(1, 21): H.stip(2 * i, rho * (1 - rho) ** (i - 1), 4, C.ZWART)
    H.xas(10); H.yas(0.1); H.rand()
    img.save(C.OUT + '31V08_wielcramer_in.png')
uit(); inn()
print(f'klaar {time.time() - T0:.1f} s')
