"""Ronde 25, idee 1: minimale beschrijvingslengte (MDL) van de eerste N stippen (volgorde m) met een rechte als model.
Model = kleinste-kwadratenrechte Y = sX + c in de gekozen assen plus de strook [e_min, e_max] van residuen; de data worden dan gecodeerd als
'welke N roosterpunten binnen de strook' (log2 C(K_strook, N)) tegen ruw 'welke N roosterpunten in de doos' (log2 C(K_doos, N)).
K wordt exact geteld op het (a, b)-rooster (a + b oneven, a - b >= 3, 0 <= b < a, doos = omhullende van de N stippen), per b met bisectie op a
(de residufunctie is voor vaste b monotoon in a). Vergelijking: ideale hyperboolband m_min <= a^2 - b^2 <= m_max (het exacte 'ken m'-model).
Assen: (b, a), (b^2, a^2), (ln p, ln q), Pythagoras ((2ab)^2, (a^2+b^2)^2). Alles exact (Fractions) behalve de logaritmische assen (floats)."""
import sys, math, time
sys.path.insert(0, 'code')
from fractions import Fraction as Fr
from r19_common import semipriemen
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
S = semipriemen(60000)
def lchoose(K, N):  # log2 C(K, N)
    if N > K: return float('nan')
    return (math.lgamma(K+1) - math.lgamma(N+1) - math.lgamma(K-N+1)) / math.log(2)
PAREN = {
 '(b, a)':        (lambda a, b: (Fr(b), Fr(a)), True),
 '(b^2, a^2)':    (lambda a, b: (Fr(b*b), Fr(a*a)), True),
 '(ln p, ln q)':  (lambda a, b: (math.log(a-b), math.log(a+b)), False),
 'Pythagoras':    (lambda a, b: (Fr((2*a*b)**2), Fr((a*a+b*b)**2)), True),
}
def fit(pts, exact):
    n = len(pts)
    if exact: X = [p[0] for p in pts]; Y = [p[1] for p in pts]
    else: X = [Fr(p[0]) for p in pts]; Y = [Fr(p[1]) for p in pts]
    mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    s = sxy/sxx; c = my - s*mx
    e = [y - s*x - c for x, y in zip(X, Y)]
    return s, c, min(e), max(e)
def tel(dots, naam, f, exact, s, c, lo, hi):
    """Aantal roosterpunten (a, b) in de doos met residu in [lo, hi]."""
    amax = max(a for a, b in dots); bmax = max(b for a, b in dots)
    def E(a, b):
        x, y = f(a, b)
        if not exact: x, y = Fr(x), Fr(y)
        return y - s*x - c
    K = 0
    for b in range(0, bmax+1):
        a0 = b + 3
        if a0 > amax: break
        # monotonie-aanname: E stijgend in a (controle op de randen)
        if E(a0, b) > E(amax, b): raise RuntimeError(f"{naam}: residu niet monotoon bij b={b}")
        # kleinste a met E >= lo
        l, r = a0, amax + 1
        while l < r:
            m = (l + r)//2
            if E(m, b) >= lo: r = m
            else: l = m + 1
        alo = l
        l, r = a0, amax + 1
        while l < r:
            m = (l + r)//2
            if E(m, b) > hi: r = m
            else: l = m + 1
        ahi = l - 1
        if ahi < alo: continue
        # pariteit: a + b oneven
        if (alo + b) % 2 == 0: alo += 1
        if ahi < alo: continue
        K += (ahi - alo)//2 + 1
    return K
def tel_bruut(dots, f, exact, s, c, lo, hi):
    amax = max(a for a, b in dots); bmax = max(b for a, b in dots); K = 0
    for b in range(0, bmax+1):
        for a in range(b+3, amax+1):
            if (a + b) % 2 == 0: continue
            x, y = f(a, b)
            if not exact: x, y = Fr(x), Fr(y)
            e = y - s*x - c
            if lo <= e <= hi: K += 1
    return K
VAST = {'(b, a)': Fr(1), '(b^2, a^2)': Fr(1), '(ln p, ln q)': Fr(-1), 'Pythagoras': Fr(1)}
def tel_doos(dots):
    amax = max(a for a, b in dots); bmax = max(b for a, b in dots); K = 0
    for b in range(0, bmax+1):
        alo = b + 3; ahi = amax
        if (alo + b) % 2 == 0: alo += 1
        if ahi >= alo: K += (ahi - alo)//2 + 1
    return K
def tel_band(dots, mmin, mmax):
    amax = max(a for a, b in dots); bmax = max(b for a, b in dots); K = 0
    for b in range(0, bmax+1):
        alo = max(b + 3, math.isqrt(b*b + mmin - 1) + 1); ahi = min(amax, math.isqrt(b*b + mmax))
        if (alo + b) % 2 == 0: alo += 1
        if ahi >= alo: K += (ahi - alo)//2 + 1
    return K
pr("# Ronde 25 idee 1: MDL van de eerste N stippen (volgorde m). Code = log2 C(K, N) bits voor 'N roosterpunten uit K kandidaten' (+ modelkosten);")
pr("# K_doos = roosterpunten (a+b oneven, a-b >= 3) in de omhullende doos; K_strook = daarvan binnen de kleinste-kwadratenstrook van het as-paar;")
pr("# K_band = binnen de exacte hyperboolband m_min <= a^2-b^2 <= m_max (model 'ken het m-venster'). Modelkosten: strook 3 getallen, band 2 getallen, elk log2(K_doos) bits.")
pr(f"\n{'N':>6}{'M_max':>7}{'K_doos':>10}{'bits/stip':>10} | {'model':<14}{'K':>10}{'bits/stip':>10}{'winst/stip':>11}{'K/K_band':>9}")
for N in (7, 100, 1000, 10000):
    if N == 7:
        dots = [(4,1),(5,2),(8,5),(9,4),(10,3),(14,9),(15,4)]; ms = sorted(a*a-b*b for a, b in dots)
    else:
        V = S[:N]; dots = [((p+q)//2, (q-p)//2) for m, p, q in V]; ms = [m for m, p, q in V]
    Kd = tel_doos(dots); bits_raw = lchoose(Kd, N); mb = math.log2(Kd)
    Kb = tel_band(dots, ms[0], ms[-1]); bits_band = lchoose(Kb, N) + 2*mb
    pr(f"{N:>6}{ms[-1]:>7}{Kd:>10}{bits_raw/N:>10.3f} | {'hyperboolband':<14}{Kb:>10}{bits_band/N:>10.3f}{(bits_raw-bits_band)/N:>11.3f}{1.0:>9.3f}")
    for naam, (f, exact) in PAREN.items():
        if N == 10000 and naam == 'Pythagoras' and time.time() - t0 > 40: pr(f"{'':>33} | {naam:<14} overgeslagen (tijd)"); continue
        pts = [f(a, b) for a, b in dots]
        s, c, lo, hi = fit(pts, exact)
        try: K = tel(dots, naam, f, exact, s, c, lo, hi); hoe = ''
        except RuntimeError as ex: K = tel_bruut(dots, f, exact, s, c, lo, hi); hoe = ' (niet monotoon: bruut geteld)'
        bits = lchoose(K, N) + 3*mb
        # zelfde strook met de theoretische helling (1, 1, -1, 1) en alleen het intercept vrij
        sv = VAST[naam]; ev = [ (Fr(y) if not exact else y) - sv*(Fr(x) if not exact else x) for x, y in pts]
        try: Kv = tel(dots, naam, f, exact, sv, Fr(0), min(ev), max(ev))
        except RuntimeError: Kv = tel_bruut(dots, f, exact, sv, Fr(0), min(ev), max(ev))
        bitsv = lchoose(Kv, N) + 3*mb
        pr(f"{'':>33} | {naam:<14}{K:>10}{bits/N:>10.3f}{(bits_raw-bits)/N:>11.3f}{K/Kb:>9.3f}   vaste helling {sv}: K = {Kv} ({Kv/Kb:.3f} K_band), {bitsv/N:.3f} bits/stip{hoe}; LS-helling {float(s):.6f}")
    # tweedelige code: m per stip + delerpaar per m
    tau = []
    for m in ms:
        t = 0; d = 3
        while d*d < m:
            if m % d == 0: t += 1
            d += 2
        tau.append(max(t, 1))
    W = ms[-1] - ms[0] + 2
    pr(f"{'':>33} | {'geordend: m':<14}{'':>10}{(math.log2(W/2) + sum(math.log2(t) for t in tau)/N):>10.3f}   (per stip m noemen = log2(W/2) = {math.log2(W/2):.2f} bit; het delerpaar met a-b >= 3 is voor een semipriem uniek = 0 bit; de verzamelingscode is goedkoper omdat de stippen {100*N/Kb:.0f} % van de bandpunten zijn)")
    pr(f"{'':>33}   theorie: K_doos ~ a_max^2/4 = {max(a for a,b in dots)**2/4:.0f}; K_band = som over oneven m van #delers d<sqrt(m), d>=3 = {Kb}; winst/stip ~ log2(K_doos/K_band) = {math.log2(Kd/Kb):.2f} bit")
pr("\nLezing: met de theoretische helling (1, 1, -1) is de strook van (b^2,a^2), (ln p, ln q) en Pythagoras exact dezelfde verzameling als de hyperboolband (Y - X = m, resp. m^2, ln m),")
pr("dus K = K_band en identieke MDL; de kleine verschillen met de kleinste-kwadratenhelling zijn fit-ruis (de LS-rechte kantelt door de puntverdeling, het meest in log-assen).")
pr("Elk as-paar dat de hyperboolband recht maakt ((b^2,a^2), (ln p, ln q), Pythagoras) codeert dezelfde kandidaatverzameling (de band zelf), dus MDL")
pr("maakt tussen die paren geen onderscheid: de rechte is precies de informatie 'm ligt in het venster' en niets meer (24.2). (b, a) verliest omdat een rechte")
pr("strook de gekromde band plus loze ruimte bevat. De winst van de rechte is log2(K_doos/K_band) ~ log2(M/(c ln M)) bit per stip en groeit dus met M;")
pr("voor de zeven puzzelrijen is de doos al kleiner dan de band, zodat de rechte daar niets oplevert. MDL is daarmee wel het verzoenende criterium")
pr("(het beloont geen dynamisch bereik en geen lokale rechtheid, alleen de verzameling kandidaten), maar het antwoord is: alle exact-rechte assen zijn gelijk.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r25_01.txt', 'w').write('\n'.join(out) + '\n')
