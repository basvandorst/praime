"""Ronde 19, idee 4: kaart van de goedkoopste methode over het veld (a,b). Per stip: stappen van proefdeling (index van p onder de oneven
priemen), hyperbool (d+1), Hart/Lehman one-line (gemeten), Pollard-Brent-rho (gemeten, gem. 3 zaden), SQUFOF (gemeten).
Beeld results/beelden/12_goedkoopste_methode.png; fracties per methode; per theta-bak voor alle oneven semipriemen <= 3e5."""
import sys, math, time, json
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
D = veld(); S = semipriemen(300000)
P = [p for p in priemen(1000000) if p > 2]; IDX = {p: i+1 for i, p in enumerate(P)}
isq = math.isqrt
def hyper(m):
    s = isq(m); return 1 if s*s == m else (0)  # placeholder
def d_stappen(a, m):
    s = isq(m); c = s if s*s == m else s+1; return a - c + 1
def hart(m, cap=100000):
    """Hart one-line factoring (2012; variant van Lehman 1974): k = 1,2,...: s = ceil(sqrt(k m)), t = s^2 - k m kwadraat?"""
    for k in range(1, cap):
        km = k*m; s = isq(km)
        if s*s < km: s += 1
        t = s*s - km; r = isq(t)
        if r*r == t:
            g = math.gcd(s - r, m)
            if 1 < g < m: return k
    return -1
def rho(m, c, cap=10**6):
    """Pollard-rho met Brent-cyclusdetectie, x^2+c; geeft iteraties."""
    y = 2; r = 1; q = 1; it = 0; g = 1; x = ys = 2
    while g == 1:
        x = y
        for _ in range(r): y = (y*y + c) % m; it += 1
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(64, r-k)):
                y = (y*y + c) % m; it += 1; q = q*abs(x-y) % m
            g = math.gcd(q, m); k += 64
        r *= 2
        if it > cap: return -1
    if g == m:
        while True:
            ys = (ys*ys + c) % m; it += 1; g = math.gcd(abs(x-ys), m)
            if g > 1: break
    return it if 1 < g < m else -1
def squfof(m, cap=20000):
    """SQUFOF (Shanks 1975), vermenigvuldigers 1,3,5,7,11; telt iteraties (voorwaarts + achterwaarts) cumulatief."""
    it = 0
    for k in (1, 3, 5, 7, 11, 15, 21, 33):
        kN = k*m; s = isq(kN)
        if s*s == kN: continue
        Pp = s; Q0 = 1; Q1 = kN - s*s; i = 0
        cap = it + 30*isq(isq(m)) + 300   # per vermenigvuldiger: cyclus zonder bruikbaar kwadraat afbreken
        while it < cap:
            i += 1; it += 1
            b = (s + Pp)//Q1; Pn = b*Q1 - Pp; Qn = Q0 + b*(Pp - Pn)
            Q0, Q1, Pp = Q1, Qn, Pn
            if i % 2 == 1:
                r = isq(Q1)
                if r*r == Q1:
                    b = (s - Pp)//r; P2 = b*r + Pp; Qa = r; Qb = (kN - P2*P2)//r
                    if Qb == 0: break
                    while it < cap:
                        it += 1
                        b = (s + P2)//Qb; Pn = b*Qb - P2; Qn = Qa + b*(P2 - Pn)
                        if Pn == P2: break
                        Qa, Qb, P2 = Qb, Qn, Pn
                    g = math.gcd(m, P2)
                    if 1 < g < m: return it
                    # triviaal: ga voorwaarts verder
        # volgende vermenigvuldiger
    return -1
# gewichten: tijd per stap t.o.v. een hyperboolstap (ijking ronde 16.6 in C: rho 14,1; proefdeling ~1 modulo ~1; Hart/SQUFOF ~2: isqrt + deling)
W = {'proef': 1.0, 'hyper': 1.0, 'hart': 2.0, 'rho': 14.1, 'squfof': 2.0}
NAMEN = ['proef', 'hyper', 'hart', 'rho', 'squfof']
def kosten(a, b, m, p, q):
    k = {'proef': IDX[p], 'hyper': d_stappen(a, m), 'hart': hart(m)}
    rs = [rho(m, c) for c in (1, 2, 3)]; rs = [r for r in rs if r > 0]
    k['rho'] = sum(rs)/len(rs) if rs else float('inf')
    sq = squfof(m); k['squfof'] = sq if sq > 0 else float('inf')
    return k
def goedkoopst(k, gewogen):
    return min(NAMEN, key=lambda n: k[n]*(W[n] if gewogen else 1))
# veld
tel = {False: {n: 0 for n in NAMEN}, True: {n: 0 for n in NAMEN}}; faal = {n: 0 for n in NAMEN}
kaart = {}
som = {n: 0.0 for n in NAMEN}
for r in D:
    a, b, m, p, q = r[:5]; k = kosten(a, b, m, p, q)
    for n in NAMEN:
        if k[n] == float('inf') or k[n] < 0: faal[n] += 1
        else: som[n] += k[n]
    for g in (False, True): tel[g][goedkoopst(k, g)] += 1
    kaart[(a, b)] = (goedkoopst(k, False), goedkoopst(k, True), k)
pr("=== Veld 13861 (priemen < 1000): goedkoopste methode per stip, in ruwe stappen en tijd-gewogen (gewichten t.o.v. hyperboolstap: " + ', '.join(f"{n} {W[n]}" for n in NAMEN) + ")")
pr("    stappen: proefdeling = index van p onder de oneven priemen; hyperbool = d+1; Hart = k (one-line factoring, Hart 2012 / Lehman 1974); rho = Brent-iteraties (gem. 3 zaden); SQUFOF = iteraties (Shanks 1975). Alles bekende technieken; nieuw is de kaart.")
for g in (False, True):
    pr(f"  {'tijd-gewogen' if g else 'ruwe stappen'}: " + ', '.join(f"{n} {tel[g][n]} ({100*tel[g][n]/len(D):.1f} %)" for n in NAMEN))
pr("  gemiddelde stappen per methode over het veld: " + ', '.join(f"{n} {som[n]/(len(D)-faal[n]):.1f}" for n in NAMEN) + "; mislukt (cap/geen factor): " + ', '.join(f"{n} {faal[n]}" for n in NAMEN))
pr("  puzzelrijen (a, b, m): stappen per methode en winnaar (ruw / gewogen):")
for r in sorted(D, key=lambda r: r[2]):
    if r[2] in RIJEN_M:
        g0, g1, k = kaart[(r[0], r[1])]
        pr(f"    m={r[2]:>4} (a={r[0]:>2}, b={r[1]:>2}): " + ', '.join(f"{n} {k[n]:.0f}" for n in NAMEN) + f"  -> {g0} / {g1}")
# waar wint wie: per band van b/a (theta) en per grootte
pr("  winnaar (ruw) naar theta-band b/a in het veld:")
bands = [(0, 0.05), (0.05, 0.2), (0.2, 0.5), (0.5, 0.8), (0.8, 0.95), (0.95, 1.0)]
for lo, hi in bands:
    sub = [kaart[(r[0], r[1])][0] for r in D if lo <= r[1]/r[0] < hi]
    if sub: pr(f"    b/a in [{lo},{hi}): n={len(sub):>5}  " + ', '.join(f"{n} {100*sub.count(n)/len(sub):.0f} %" for n in NAMEN))
# beeld: a op x (1..1000), b op y; kleur per winnaar (ruw); 1 px per eenheid, 2x schaal
KL = {'proef': (42, 120, 214), 'hyper': (217, 163, 0), 'hart': (44, 154, 91), 'rho': (194, 51, 143), 'squfof': (120, 120, 120)}
sc = 1; im = Img(1000*sc + 10, 500*sc + 10)
for (a, b), (g0, g1, k) in kaart.items():
    im.rect(5 + (a-1)*sc, 5 + (499 - b)*sc, 5 + a*sc, 5 + (500 - b)*sc, KL[g0])
for r in D:
    if r[2] in RIJEN_M: im.ring(5 + (r[0]-0.5)*sc, 5 + (499.5 - r[1])*sc, 6, 2, (0, 0, 0))
im.save('results/beelden/12_goedkoopste_methode.png')
pr("  beeld results/beelden/12_goedkoopste_methode.png: x = a (1..1000), y = b (0..500); blauw proefdeling, goud hyperbool, groen Hart, paars rho, grijs SQUFOF; zwarte ringen = puzzelrijen")
# alle oneven semipriemen <= 3e5 per theta-bak: gemiddelde stappen en winnaarfractie
pr("\n=== Alle oneven semipriemen <= 3e5 (52 682), per theta-bak (theta = ln(q/p)/2): gemiddelde stappen per methode en winnaar-fracties (ruw / gewogen)")
P2 = [p for p in priemen(300000//3) if p > 2]; IDX2 = {p: i+1 for i, p in enumerate(P2)}; IDX.update(IDX2)
bak = {}
for m, p, q in S:
    th = 0.5*math.log(q/p); key = min(int(th), 6)
    a, b = (p+q)//2, (q-p)//2
    k = kosten(a, b, m, p, q)
    e = bak.setdefault(key, {'n': 0, 'som': {n: 0.0 for n in NAMEN}, 'win': {n: 0 for n in NAMEN}, 'wing': {n: 0 for n in NAMEN}})
    e['n'] += 1
    for n in NAMEN:
        if k[n] != float('inf'): e['som'][n] += k[n]
    e['win'][goedkoopst(k, False)] += 1; e['wing'][goedkoopst(k, True)] += 1
tot = {n: 0 for n in NAMEN}; totg = {n: 0 for n in NAMEN}
for key in sorted(bak):
    e = bak[key]
    pr(f"  theta in [{key},{key+1 if key < 6 else 'inf'}): n={e['n']:>6}  gem. stappen: " + ', '.join(f"{n} {e['som'][n]/e['n']:.1f}" for n in NAMEN)
       + "  | winnaar ruw: " + ', '.join(f"{n} {100*e['win'][n]/e['n']:.0f}%" for n in NAMEN) + "  | gewogen: " + ', '.join(f"{n} {100*e['wing'][n]/e['n']:.0f}%" for n in NAMEN))
    for n in NAMEN: tot[n] += e['win'][n]; totg[n] += e['wing'][n]
pr("  totaal <= 3e5: ruw " + ', '.join(f"{n} {100*tot[n]/len(S):.1f}%" for n in NAMEN) + " | gewogen " + ', '.join(f"{n} {100*totg[n]/len(S):.1f}%" for n in NAMEN))
pr(f"rekentijd {time.time()-t0:.1f} s")
open('results/r19_04.txt', 'w').write('\n'.join(out) + '\n')
