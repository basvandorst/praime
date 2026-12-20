"""Ronde 16, idee 7: orde-index. ord_m(a) | lambda(m) = (m-2f+1)/g, g = ggd(p-1,q-1) = ggd(p-1,2b).
Gegeven de orde r van a: kandidaten f_t = (m+1-r*t)/2, t = 1,2,...; het ware f zit bij t = I(a) = phi(m)/r (de index)."""
import sys, math, random, time, statistics
sys.path.insert(0, '.')
from r14_common import controle, rijen_pqfb, priemen, is_sq, miller_rabin
random.seed(16)
t0 = time.time()

def factor(n):
    out = {}; d = 2
    while d * d <= n:
        while n % d == 0: out[d] = out.get(d, 0) + 1; n //= d
        d += 1 if d == 2 else 2
    if n > 1: out[n] = out.get(n, 0) + 1
    return out

def orde(a, m, lam, lamf):
    r = lam
    for l in lamf:
        while r % l == 0 and pow(a, r // l, m) == 1: r //= l
    return r

def stappen_via_orde(m, r):
    """Zoek f uit de orde r: t = 1,2,... tot f_t^2 - m kwadraat; geeft (t, f)."""
    t = 0
    while True:
        t += 1
        num = m + 1 - r * t
        if num <= 0: return None
        if num % 2: continue
        f = num // 2
        if f * f > m and is_sq(f * f - m) and f - math.isqrt(f*f - m) > 1: return t, f

def analyse(p, q, na=200):
    m = p * q; f = (p + q) // 2; b = (q - p) // 2
    g = math.gcd(p - 1, q - 1); lam = (p - 1) * (q - 1) // g; phi = (p - 1) * (q - 1)
    assert g == math.gcd(p - 1, 2 * b) and lam == (m - 2 * f + 1) // g
    lamf = list(factor(lam))
    idx = []
    for _ in range(na):
        a = random.randrange(2, m - 1)
        if math.gcd(a, m) != 1: continue
        r = orde(a, m, lam, lamf)
        I = phi // r
        assert I % g == 0
        idx.append(I)
    return m, f, b, g, lam, idx

uit = []
# 1. zeven rijen met a = 2
uit.append("Zeven rijen, a = 2: m, f, b, g = ggd(p-1,q-1), lambda, ord_m(2), index I(2) = phi/ord, stappen tot f (moet = I)")
for n, p, q, f, b in rijen_pqfb():
    m = p * q; g = math.gcd(p-1, q-1); lam = (p-1)*(q-1)//g
    r = orde(2, m, lam, list(factor(lam))); I = (p-1)*(q-1)//r
    t, ff = stappen_via_orde(m, r); assert ff == f and t == I, (m, t, I)
    uit.append(f"  n={n:6d} m={m:4d} f={f:2d} b={b} g={g:2d} lambda={lam:4d} ord(2)={r:4d} I(2)={I:3d} stappen={t}")
# 2. 98 getallen, 200 willekeurige a elk
def samenvat(label, lijst):
    alle = [i for _, _, _, _, _, idx in lijst for i in idx]
    gs = [g for _, _, _, g, _, _ in lijst]
    med = statistics.median(alle); gem = statistics.mean(alle)
    p2 = sum(i <= 2 for i in alle)/len(alle); p10 = sum(i <= 10 for i in alle)/len(alle)
    pg = sum(i == g for *_, g, _, idx in [(0,0,0,g,0,idx) for _, _, _, g, _, idx in lijst] for i in idx)/len(alle)
    uit.append(f"{label}: {len(lijst)} getallen x ~200 a: mediaan I = {med:g}, gemiddeld I = {gem:.1f}, P(I<=2) = {p2:.3f}, P(I<=10) = {p10:.3f}, "
               f"P(I = g, minimaal) = {pg:.3f}; g: mediaan {statistics.median(gs):g}, max {max(gs)}, P(g=2) = {sum(g==2 for g in gs)/len(gs):.2f}")
lijst98 = [analyse(p, q) for _, p, q, _, _ in rijen_pqfb() + controle(50)]
# controle: via orde gevonden f klopt, voor 1 a per getal
ok = 0
for (_, p, q, f, b), (m, _, _, g, lam, idx) in zip(rijen_pqfb() + controle(50), lijst98):
    a = random.randrange(2, m-1)
    while math.gcd(a, m) != 1: a = random.randrange(2, m-1)
    r = orde(a, m, lam, list(factor(lam))); t, ff = stappen_via_orde(m, r)
    ok += (ff == f and t == (p-1)*(q-1)//r)
uit.append(f"Validatie orde -> f op 98 getallen (1 willekeurige a elk): {ok}/98 exact, stappen = I(a) telkens")
samenvat("98 getallen (7 rijen + 91 controles)", lijst98)
# 3. willekeurige semipriemen ~1e6 en ~1e9
P3 = [p for p in priemen(1300) if 700 < p]; P45 = [p for p in priemen(40000) if 25000 < p]
l6 = []; l9 = []
for _ in range(30):
    p, q = sorted(random.sample(P3, 2)); l6.append(analyse(p, q))
    p, q = sorted(random.sample(P45, 2)); l9.append(analyse(p, q))
samenvat("30 semipriemen ~1e6", l6); samenvat("30 semipriemen ~1e9", l9)
# 4. verdeling van I als veelvoud van g: I/g
alle_ig = [i // g for *_, g, _, idx in [(0,0,0,g,0,idx) for _, _, _, g, _, idx in lijst98 + l6 + l9] for i in idx]
uit.append(f"I/g over alles: P(I/g = 1) = {sum(x==1 for x in alle_ig)/len(alle_ig):.3f}, P(I/g <= 2) = {sum(x<=2 for x in alle_ig)/len(alle_ig):.3f}, "
           f"P(I/g <= 4) = {sum(x<=4 for x in alle_ig)/len(alle_ig):.3f}, mediaan I/g = {statistics.median(alle_ig):g}")
# 5. g als functie van b: g = ggd(p-1, 2b); census over alle paren p<q<1000
pr = [p for p in priemen(1000) if p > 2]; gb = {}
for i, p in enumerate(pr):
    for q in pr[i+1:]:
        b = (q-p)//2; g = math.gcd(p-1, 2*b); gb.setdefault(b, []).append(g)
uit.append("g = ggd(p-1, 2b) per b (alle paren p<q<1000): b, aantal, gemiddeld g, P(g=2), P(g=2b) ")
for b in (1, 2, 3, 4, 5, 6, 9, 12, 15):
    L = gb[b]; uit.append(f"  b={b:2d} n={len(L):5d} gem g={statistics.mean(L):5.2f} P(g=2)={sum(g==2 for g in L)/len(L):.2f} P(g=2b)={sum(g==2*b for g in L)/len(L):.2f}")
uit.append("")
uit.append("Stellingen (gecontroleerd in de asserts): g = ggd(p-1,q-1) = ggd(p-1,2b) >= 2; lambda = (m-2f+1)/g; ord_m(a) | lambda, dus I(a) = phi/ord is een veelvoud van g")
uit.append("en de orde-puzzel 'orde -> f' kost precies I(a) kandidaten (t = 1..I), dus minstens g >= 2 en nooit 1. Het ware f is de eerste t waarvoor f_t^2 - m een kwadraat is.")
uit.append("Eerlijk: orde-vinden is het klassieke Shor-probleem (klassiek exponentieel); nieuw is de exacte telling I(a) en de koppeling g | 2b met de puzzelparameter b.")
uit.append(f"looptijd {time.time()-t0:.1f} s")
txt = "\n".join(uit); print(txt); open('../results/r16_07.txt', 'w').write(txt + "\n")
