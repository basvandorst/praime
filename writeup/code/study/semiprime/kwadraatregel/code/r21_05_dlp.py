"""Ronde 21, idee 5: opbrengstschatting van de dubbele-grote-priem-variatie (DLP) voor de eigen SIQS op 60 cijfers.
De worker van siqs.py wordt in-proces gedraaid met (A) de gewone LP-grens, (B) enkelvoudige grote priemen tot pmax^2 en (C) cofactoren tot LP^2 (twee grote priemen);
bij gelijk zeefwerk (zelfde polynomen) telt union-find het aantal onafhankelijke cykels = extra relaties. Bekende techniek (Lenstra-Manasse 1994); nieuw is alleen de meting op onze code."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import siqs as S
from r14_common import miller_rabin, priemen
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
class Stop(Exception): pass
class Q:
    def __init__(s, P): s.P = P; s.items = []; s.npoly = 0
    def put(s, item):
        s.items.append(item); s.npoly = item[2]
        if s.npoly >= s.P: raise Stop
class Ev:
    def is_set(s): return False
def rho_split(n):
    """Pollard-Brent in Python voor n < 1e14 samengesteld; geeft een factor."""
    for c in (1, 2, 3, 5):
        y, r, q, g = 2, 1, 1, 1; x = ys = y
        while g == 1:
            x = y
            for _ in range(r): y = (y*y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y*y + c) % n; q = q * abs(x - y) % n
                g = math.gcd(q, n); k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys*ys + c) % n; g = math.gcd(abs(x - ys), n)
        if 1 < g < n: return g
    return None
class UF:
    def __init__(s): s.p = {}
    def find(s, x):
        s.p.setdefault(x, x)
        while s.p[x] != x: s.p[x] = s.p[s.p[x]]; x = s.p[x]
        return x
    def union(s, a, b):
        """geeft True als de kant een cykel sluit"""
        ra, rb = s.find(a), s.find(b)
        if ra == rb: return True
        s.p[ra] = rb; return False
def run(N, digits, mode, P, sd=7):
    F, M, s = S.params(digits)
    smallp = priemen(5000); k = S.knuth_schroeppel(N, smallp); kN = k*N
    fb, tsq = S.factor_base(kN, F); pmax = fb[-1]
    LP = min(pmax*pmax, pmax*100)
    lp_worker = {'A': LP, 'B': pmax*pmax, 'C': LP*LP}[mode]
    q = Q(P); t1 = time.time()
    try: S.worker(0, N, kN, k, fb, tsq, M, s, lp_worker, 1.5, sd*1000, q, Ev())
    except Stop: pass
    tz = time.time() - t1
    # classificeer en tel cykels als functie van het aantal polynomen
    uf = UF(); fulls = 0; single = 0; dlp = 0; cyc_single = 0; cyc_total = 0; big_single = 0; cand = 0; splitfail = 0; dlp_toolarge = 0
    seenX = set(); curve = []
    uf1 = UF()  # alleen enkelvoudige
    ts = 0.0
    for wid, batch, npoly in q.items:
        for rel in batch:
            X, exps, Qc = rel[:3]; cand += 1
            if X in seenX: continue
            seenX.add(X)
            if Qc == 1: fulls += 1; continue
            if Qc < LP:
                single += 1
                if uf1.union(1, Qc): cyc_single += 1
                if uf.union(1, Qc): cyc_total += 1
                continue
            if Qc < pmax*pmax or miller_rabin(Qc, 10):
                big_single += 1   # priem boven de LP-grens: alleen in mode B/C zichtbaar
                if mode == 'B':
                    if uf1.union(1, Qc): cyc_single += 1
                    if uf.union(1, Qc): cyc_total += 1
                continue
            # samengesteld: twee grote priemen?
            tt = time.time(); g = rho_split(Qc); ts += time.time() - tt
            if g is None: splitfail += 1; continue
            h = Qc // g
            if g < LP and h < LP:
                dlp += 1
                if uf.union(g, h): cyc_total += 1
            else: dlp_toolarge += 1
        curve.append((npoly, fulls, cyc_single, cyc_total))
    return dict(F=F, M=M, pmax=pmax, LP=LP, k=k, polys=q.npoly, t_zeef=tz, cand=cand, fulls=fulls, single=single, big_single=big_single, dlp=dlp,
                cyc_single=cyc_single, cyc_total=cyc_total, splitfail=splitfail, dlp_toolarge=dlp_toolarge, t_split=ts, curve=curve)
digits = 60
N, p, qv = S.random_semiprime(digits, random.Random(7 + digits))
pr(f"# Ronde 21 idee 5: dubbele grote priemen (DLP) in de eigen SIQS, {digits} cijfers, N = {N}")
pr("# worker in-proces (1 kern), zelfde N, zaad en aantal polynomen per modus; A = gewone LP-grens (100 pmax), B = enkelvoudig tot pmax^2, C = cofactor tot LP^2 (DLP, split met rho)")
P = 6000
R = {}
for mode in ('A', 'B', 'C'):
    if time.time() - t0 > 45: pr(f"  modus {mode} overgeslagen (tijdbudget)"); break
    r = run(N, digits, mode, P); R[mode] = r
    pr(f"\n=== modus {mode}: F={r['F']} pmax={r['pmax']} LP={r['LP']} k={r['k']}; {r['polys']} polynomen, zeef+scan {r['t_zeef']:.2f} s ({1000*r['t_zeef']/r['polys']:.2f} ms/polynoom), kandidaten {r['cand']} ({r['cand']/r['polys']:.2f}/polynoom)")
    pr(f"  vol {r['fulls']}, enkelvoudig partieel (< LP) {r['single']}, priem-cofactor boven LP {r['big_single']}, DLP {r['dlp']} (te groot {r['dlp_toolarge']}, split mislukt {r['splitfail']}, splittijd {r['t_split']:.2f} s)")
    pr(f"  relaties bij {r['polys']} polynomen: vol {r['fulls']} + cykels enkelvoudig {r['cyc_single']} + extra cykels via DLP {r['cyc_total']-r['cyc_single']} = {r['fulls']+r['cyc_total']}")
    pts = [c for c in r['curve'] if c[0] in {c2[0] for c2 in r['curve']}]
    sel = [r['curve'][int(i*(len(r['curve'])-1)/5)] for i in range(6)]
    pr("  groei (polynomen: vol, cykels enkel, cykels totaal): " + '; '.join(f"{a}: {b}, {c}, {d}" for a, b, c, d in sel))
if 'A' in R and 'C' in R:
    a, c = R['A'], R['C']
    ra = a['fulls'] + a['cyc_total']; rc = c['fulls'] + c['cyc_total']
    pr(f"\nWinst bij gelijk zeefwerk ({P} polynomen): A {ra} relaties, C {rc} relaties -> factor {rc/max(1,ra):.2f} in relaties; maar zeef+scan kost in C {c['t_zeef']/a['t_zeef']:.2f}x zoveel tijd (meer kandidaten door de lagere drempel, Python-scan) plus {c['t_split']:.1f} s splitten.")
    pr(f"  Netto in relaties per seconde: A {ra/a['t_zeef']:.1f}/s, C {rc/(c['t_zeef']+c['t_split']):.1f}/s -> factor {rc/(c['t_zeef']+c['t_split'])/(ra/a['t_zeef']):.2f}.")
    need = a['F'] + 24
    # kwadratische extrapolatie van cykels: cyc ~ beta * polys^2, vol ~ alpha * polys
    def extrap(r):
        n = r['polys']; al = r['fulls']/n; be = r['cyc_total']/n**2
        # los al*x + be*x^2 = need op
        x = (-al + math.sqrt(al*al + 4*be*need)) / (2*be) if be > 0 else need/al
        return x
    xa, xc = extrap(a), extrap(c)
    pr(f"  Extrapolatie (vol lineair, cykels kwadratisch in het aantal polynomen) tot {need} relaties: A {xa:.0f} polynomen, C {xc:.0f} polynomen -> DLP spaart {100*(1-xc/xa):.0f} % zeefwerk op {digits} cijfers.")
    if 'B' in R:
        b = R['B']; xb = extrap(b); pr(f"  Alleen een hogere enkelvoudige grens (B, LP = pmax^2): {b['fulls']+b['cyc_total']} relaties, {xb:.0f} polynomen nodig -> spaart {100*(1-xb/xa):.0f} %.")
pr("\nLezing. Literatuur: DLP geeft bij 80-100 cijfers een factor 2-2,5 in zeefwerk (Lenstra-Manasse 1994, Contini 1997); op 60 cijfers is de winst kleiner omdat de grafiek van grote")
pr("priemen nog dun is (cykels ~ kwadratisch in het aantal partiëlen). Onze implementatie betaalt de lagere drempel in Python-scantijd; in een C-scan met resieving verdwijnt die kostenpost grotendeels.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r21_05.txt', 'w').write('\n'.join(out) + '\n')
