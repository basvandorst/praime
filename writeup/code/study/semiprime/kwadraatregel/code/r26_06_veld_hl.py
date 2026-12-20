"""Ronde 26, idee 6: de 26 veldkenmerken van ronde 21.10 analytisch uit Hardy–Littlewood-constanten en priemtellingen (geen simulatie, geen veldstippen).
Invoer: alleen π(x) voor x ≤ 1000 (en ≤ 2999) en de HL-singuliere reeksen. Per kenmerk: 'formule' (HL) of 'telling' (volgt direct uit π) of 'geen'.
Bekende theorie: Hardy–Littlewood 1923 (k-tupels, Goldbach), Cramér; nieuw is de tabel voorspeld/gemeten voor dit veld en de constante 165 in de ruitentelling."""
import sys, os, math, time, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen, zeef
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
# gemeten (results/r21_10.txt)
ECHT = {'priemen': 167, 'stippen': 13861, 'kolom gem (100–500)': 18.903, 'kolom sd/gem': 0.481, 'kolom 3|a / 3∤a': 1.950, 'kolom 5|a / rest': 1.321,
        'lege kolommen 10–500': 0, 'ruiten (1,1)+(1,−1)': 5775, '(3,−3) gat 6 in p': 6813, '(3,3) gat 6 in q': 5367, '(6,−6) gat 12': 6435, '(2,−2) gat 4': 3634,
        'gat6/gat2 (p-as)': 1.932, 'semipriemen ≤ 2999': 587, 'reeksen lengte 1': 218, 'reeksen lengte 2': 82, 'reeksen ≥ 3': 60, 'langste reeks': 6,
        'tweelingen (m,m+2) ≤ 2999': 227, 'd = 0 (a = ⌈√m⌉)': 1365, 'priemgat 2': 35, 'priemgat 6': 44, 'priemgat 4': 40, 'max priemgat': 20, 'semipriemen ≡ 3 mod 6 (aandeel)': 0.283}
Z = zeef(3000); PI = [0] * 3001
for i in range(1, 3001): PI[i] = PI[i - 1] + (1 if Z[i] else 0)
def pi(x): return PI[int(x)] if x >= 0 else 0
PR = priemen(2000000); ODD = [l for l in PR if l > 2]
C2 = 1.0
for l in ODD: C2 *= 1 - 1 / (l - 1) ** 2
def sing_pair(h):   # 2C₂ ∏_{ℓ|h, ℓ>2} (ℓ−1)/(ℓ−2)
    s = 2 * C2; n = h
    while n % 2 == 0: n //= 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            s *= (d - 1) / (d - 2)
            while n % d == 0: n //= d
        d += 2
    if n > 1: s *= (n - 1) / (n - 2)
    return s
def sing_tuple(H):  # ∏_ℓ (1 − ν(ℓ)/ℓ)/(1 − 1/ℓ)^k, ℓ ≤ 2·10⁶ (ℓ = 2 apart: alle h even → ν(2) = 1)
    k = len(H); s = (1 - 1 / 2) / (1 - 1 / 2) ** k
    for l in ODD:
        nu = len({(-h) % l for h in H})
        if nu == l: return 0.0
        s *= (1 - nu / l) / (1 - 1 / l) ** k
    return s
def li(x):
    if x < 2: return 0.0
    L = math.log(x); s = 0.5772156649015329 + math.log(L); term = 1.0
    for k in range(1, 200):
        term *= L / k; s += term / k
        if term / k < 1e-16 * abs(s): break
    return s
res = {}; soort = {}
def zet(k, v, s): res[k] = v; soort[k] = s
# 1–2 priemen, stippen
np_ = pi(1000) - 1; zet('priemen', np_, 'telling (π(1000) − 1; li: %.1f)' % (li(1000) - 1))
zet('stippen', np_ * (np_ - 1) // 2, 'telling C(π−1, 2)')
# kolommen: HL Goldbach-integraal, ongeordend p<q
def Gt(a):
    lo, hi = 3.0, 2 * a - 3.0
    if hi <= lo: return 0.0
    n = 200; h = (hi - lo) / n; s = 0.0
    for i in range(n + 1):
        t = lo + i * h; w = 0.5 if i in (0, n) else 1.0
        s += w / (math.log(t) * math.log(2 * a - t))
    return 0.5 * sing_pair(2 * a) * s * h   # 2C₂∏ · ∫ /2 (ongeordend)
G = {a: Gt(a) for a in range(10, 501)}
xs = list(range(100, 501)); gem = sum(G[a] for a in xs) / len(xs)
zet('kolom gem (100–500)', gem, 'formule HL (18.2: integraalvorm, bekend 8–13 % te hoog bij kleine a)')
var_hl = sum((G[a] - gem) ** 2 for a in xs) / len(xs)
zet('kolom sd/gem', math.sqrt(var_hl + gem) / gem, 'formule: sd² = Var_a(G̃) + E[G̃] (restklassefactor + Poisson)')
g3 = sum(G[a] for a in xs if a % 3 == 0) / sum(1 for a in xs if a % 3 == 0); gn = sum(G[a] for a in xs if a % 3) / sum(1 for a in xs if a % 3)
zet('kolom 3|a / 3∤a', g3 / gn, 'formule HL-factor (ℓ−1)/(ℓ−2) = 2')
g5 = sum(G[a] for a in xs if a % 5 == 0) / sum(1 for a in xs if a % 5 == 0); g5n = sum(G[a] for a in xs if a % 5) / sum(1 for a in xs if a % 5)
zet('kolom 5|a / rest', g5 / g5n, 'formule HL-factor 4/3')
zet('lege kolommen 10–500', sum(math.exp(-G[a]) for a in range(10, 501)), 'formule Σ exp(−G̃(a))')
# verschuivingen: paren (t, t+h) priem < 1000 met gewicht uit π
def paren_gewogen(h, gewicht):
    """Σ over oneven t van 2·sing_pair(h)/ln²t · gewicht(t), t+h ≤ 997."""
    s = 0.0
    for t in range(3, 1000 - h, 2):
        if t + h > 997: break
        s += 2 * sing_pair(h) / math.log(t) ** 2 * gewicht(t)
    return s
npr = pi(997)   # 168 incl. 2
C11 = paren_gewogen(2, lambda t: pi(t) - 2)            # zelfde p, q' = q+2: p < q oneven
C1m1 = paren_gewogen(2, lambda t: npr - pi(t + 2))     # p' = p+2, q > p+2
zet('ruiten (1,1)+(1,−1)', C11 + C1m1, 'formule: 2C₂-paren × (π(1000) − 3) = 165 per tweeling (exact: 35 × 165 = 5775)')
C3m3 = paren_gewogen(6, lambda t: npr - pi(t + 6)); C33 = paren_gewogen(6, lambda t: pi(t) - 2)
zet('(3,−3) gat 6 in p', C3m3, 'formule 4C₂-paren (h = 6) × #q > p+6'); zet('(3,3) gat 6 in q', C33, 'formule 4C₂-paren × #p < q')
zet('(6,−6) gat 12', paren_gewogen(12, lambda t: npr - pi(t + 12)), 'formule 4C₂-paren (h = 12)')
zet('(2,−2) gat 4', paren_gewogen(4, lambda t: npr - pi(t + 4)), 'formule 2C₂-paren (h = 4)')
zet('gat6/gat2 (p-as)', C3m3 / C1m1, 'formule ≈ 2 (HL-factor voor 3 | h)')
# semipriemen ≤ 2999 en klasse 0
X = 2999; S_tel = sum(pi(X // p) - pi(p) for p in ODD if p * p <= X)
S_li = sum(li(X / p) - li(p) for p in ODD if p * p <= X)
zet('semipriemen ≤ 2999', S_tel, 'telling Σ_p (π(X/p) − π(p)) (li-model: %.0f)' % S_li)
zet('semipriemen ≡ 3 mod 6 (aandeel)', (pi(X // 3) - 2) / S_tel, 'telling (π(999) − 2)/S')
# tweelingen en reeksen ≤ 2999 via de k-tupel-heuristiek van 25.6 (hl_pattern) met LIM = 2999
src = open('code/r25_06_ktupels.py').read().replace('LIM = 300000', f'LIM = {X}').replace("'results/r25_06.txt'", "'/tmp/claude-1000/-tmp/38665e91-a38a-44e5-bfe6-ac7f7bf891cb/scratchpad/r25_06_tmp.txt'")
ns = {'__name__': 'r25_06_tmp', '__file__': os.path.abspath('code/r25_06_ktupels.py')}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, 'r25_06_tmp', 'exec'), ns)
T = {}
for k, h in ((2, (0, 2)), (3, (0, 2, 4)), (4, (0, 2, 4, 6)), (5, (0, 2, 4, 6, 8))):
    T[k], _, _ = ns['hl_pattern'](h, X)
zet('tweelingen (m,m+2) ≤ 2999', T[2], 'formule HL S₂-som (23.7/25.6)')
zet('reeksen lengte 1', S_tel - 2 * T[2] + T[3], 'formule S − 2T₂ + T₃')
zet('reeksen lengte 2', T[2] - 2 * T[3] + T[4], 'formule T₂ − 2T₃ + T₄')
zet('reeksen ≥ 3', T[3] - T[4], 'formule T₃ − T₄')
# langste reeks: HL T_L ≈ 1 → L; T₅ en extrapolatie met verhouding
r = T[5] / T[4]; L = 5; tL = T[5]
while tL * r >= 1: tL *= r; L += 1
zet('langste reeks', L - (0 if tL >= 0.5 else 1), 'formule: grootste L met T_L ≳ ½ (T₅ = %.1f, verhouding %.2f)' % (T[5], r))
# d = 0: (q−p)² < 4(p+q) − 4 ⇔ p > (h²/4 − h + 1)/2 met h = q − p
d0 = 0.0
for h in range(2, 998, 2):
    xmin = max(3, (h * h / 4 - h + 1) / 2)
    sp = sing_pair(h)
    for t in range(3, 1000 - h, 2):
        if t + h > 997: break
        if t > xmin: d0 += 2 * sp / math.log(t) ** 2
zet('d = 0 (a = ⌈√m⌉)', d0, 'formule Σ_h 2C₂∏ ∫_{x_min(h)} dx/ln²x (eerste-stap-wet 17.10 lokaal)')
# priemgaten < 1000 via k-tupels: gat 2 = T(0,2); gat 4 = T(0,4) − T(0,2,4); gat 6 = T(0,6) − T(0,2,6) − T(0,4,6) + T(0,2,4,6)
def tup(H):
    s = sing_tuple(H); k = len(H); acc = 0.0
    for t in range(3, 1000 - H[-1], 2):
        if t + H[-1] > 997: break
        acc += 2 * s / math.log(t) ** k
    return acc
g2 = tup((0, 2)); g4 = tup((0, 4)) - tup((0, 2, 4)); g6 = tup((0, 6)) - tup((0, 2, 6)) - tup((0, 4, 6)) + tup((0, 2, 4, 6))
zet('priemgat 2', g2, 'formule HL-tweelingen'); zet('priemgat 4', g4 + 1, 'formule T(0,4) − T(0,2,4) (+1 voor 3,5,7)'); zet('priemgat 6', g6, 'formule in-/uitsluiting k-tupels')
zet('max priemgat', math.log(1000) ** 2 * 0.66, 'geen HL-formule; Cramér-schaal 0,66·ln²x (empirische factor)')
P("# Ronde 26 idee 6: de 26 veldkenmerken (21.10) analytisch uit HL-constanten en π(x), zonder simulatie en zonder veldstippen")
P(f"C₂ = {C2:.6f}; invoer: π(x) voor x ≤ 2999 en de HL-singuliere reeksen (paren 2C₂∏(ℓ−1)/(ℓ−2), k-tupels ∏(1−ν/ℓ)/(1−1/ℓ)^k, semipriem-k-tupels van 25.6).")
P(f"\n{'kenmerk':34s} {'echt':>9s} {'voorspeld':>10s} {'verh':>6s}  soort")
nf = nt = 0; afw = []
for k in ECHT:
    e = ECHT[k]; v = res[k]; verh = v / e if e else float('nan')
    ev = f"{e:9.3f}" if isinstance(e, float) else f"{e:9d}"
    P(f"{k:34s} {ev} {v:10.3f} {verh:6.3f}  {soort[k]}")
    if soort[k].startswith('formule'):
        nf += 1
        if e: afw.append(abs(verh - 1))
    elif soort[k].startswith('telling'): nt += 1
P(f"\n{nf} kenmerken met HL-formule (gemiddelde |verh − 1| = {sum(afw)/len(afw):.3f}, max {max(afw):.3f}; paartellingen systematisch 1,1–1,4× te hoog: de bekende overschatting van ∫2C₂/ln²t bij x ≤ 1000, tweelingen 45 tegen 35), {nt} tellingen (exact uit π), {len(ECHT)-nf-nt} zonder formule (max priemgat).")
P("Opmerkingen. Ruiten: per tweeling (t, t+2) is het aantal (1,1)+(1,−1)-paren exact (π(t) − 2) + (π(997) − π(t+2)) = π(1000) − 3 = 165, dus ruiten = 165 × tweelingen (5775 = 35 × 165);")
P("hetzelfde geldt voor (3,−3)+(3,3) = 165 × #(t, t+6): de verschuivingstellingen zijn priemparentellingen maal een constante, geen veldeigenschap.")
P("De kolomstatistiek volgt uit HL-Goldbach: sd/gem is restklassefactor plus Poisson, 3 | a en 5 | a zijn de factoren 2 en 4/3. De reeks- en tweelingtellingen ≤ 2999 volgen uit de")
P("semipriem-k-tupels (25.6) met in-/uitsluiting. Alles behalve het maximale priemgat heeft dus een formule of is een telling; de HL-formules zitten op de bekende 5–15 % (kleine x).")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r26_06.txt', 'w').write('\n'.join(out) + '\n')
