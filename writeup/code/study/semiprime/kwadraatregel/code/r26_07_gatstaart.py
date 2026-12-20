"""Ronde 26, idee 7: staart van de gatverdeling van oneven semipriemen tot 3·10⁹ (ruwe tellingen uit code/r26_07_gatstaart.c, results/r26_07_raw.txt).
Per decade d (10^d ≤ m < 10^{d+1}, d = 7, 8, 9): P(gat ≥ g) gemeten tegen (a) Poisson/geometrisch (1−ρ)^{k−1} met ρ = dichtheid per oneven positie,
(b) 'Gallagher-type' hazard met de paarcorrelatie g(h): P(gat ≥ 2k) ≈ ∏_{j<k} (1 − ρ g(2j))  [renewal-benadering: de kans dat positie m+2j bezet is, gegeven m bezet,
is ρ g(2j); onafhankelijkheid van de tussenliggende lege posities aangenomen], (c) per klasse m mod 3 van het linker eindpunt (m ≡ 1: m+2 is 3-voud).
Bekende theorie: Gallagher 1976 (priemgaten Poisson onder HL), Cramér; nieuw is de meting voor semipriemen en de hazard-vergelijking."""
import os, sys, math, time, re
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
raw = open('results/r26_07_raw.txt').read().split('\n')
dec = {}; cur = None
for line in raw:
    t = line.split()
    if not t: continue
    if t[0] == 'X': XMAX = int(t[1]); P(f"# Ronde 26 idee 7: gatstaart oneven semipriemen tot {XMAX:.1e}, zeef+paren {float(t[3]):.1f} s (code/r26_07_gatstaart.c)")
    elif t[0] == 'DEC': cur = int(t[1]); dec[cur] = {'nsemi': int(t[3]), 'nodd': int(t[5]), 'hist': {}, 'pairs': None}
    elif t[0] == 'HIST': dec[int(t[1])]['hist'][int(t[2])] = [int(v) for v in t[3:]]
    elif t[0] == 'PAIRS': dec[int(t[1])]['pairs'] = [int(v) for v in t[2:]]
GMAX = 200
for d in sorted(dec):
    if d < 7 or dec[d]['pairs'] is None or dec[d]['nodd'] == 0: continue
    D = dec[d]; nodd_exact = (min(XMAX, 10 ** (d + 1)) - 10 ** d) / 2; rho = D['nsemi'] / nodd_exact
    H = [sum(D['hist'][c][b] for c in range(3)) for b in range(GMAX + 1)]   # b = g/2 − 1 index: H[b] = #gaps with g = 2(b+1); laatste = overflow
    tot = sum(H)
    pairs = D['pairs']; nodd_seg = D['nodd']
    g_raw = [pairs[j - 1] / ((nodd_seg - j) * rho * rho) for j in range(1, 101)]
    tail = sum(g_raw[79:]) / 21; g = [v / tail for v in g_raw]   # genormeerd op g(h → 160..200) = 1 (24.8: daar ≈ 1 binnen ruis)
    P(f"\n=== decade 10^{d} ≤ m < {min(XMAX, 10**(d+1)):.0e}: {D['nsemi']} semipriemen, ρ = {rho:.5f} per oneven positie, gemiddeld gat {2/rho:.2f}, {tot} gaten; g(h) staart-normering {tail:.4f} (ruwe segment-normering)")
    P("  g(h) h=2..20: " + ' '.join(f"{v:.3f}" for v in g[:10]) + f"; g(6)/g(2) = {g[2]/g[0]:.3f}; max g = g({2*(g.index(max(g))+1)}) = {max(g):.3f}")
    # overlevingsfuncties
    surv = []; s = tot
    for b in range(GMAX + 1): surv.append(s / tot); s -= H[b]
    # modellen
    geo = [(1 - rho) ** b for b in range(GMAX + 1)]
    haz = [1.0]
    for b in range(1, GMAX + 1): haz.append(haz[-1] * (1 - rho * g[b - 1]) if b - 1 < 100 else haz[-1] * (1 - rho))
    P(f"  {'g':>4} {'P(gat≥g)':>10} {'geometrisch':>11} {'verh':>6} {'hazard g(h)':>11} {'verh':>6} | per klasse prev mod 3 (0,1,2): P(gat ≥ g | klasse)")
    cls_tot = [sum(D['hist'][c]) for c in range(3)]
    for gg in (2, 4, 6, 8, 10, 12, 16, 20, 26, 30, 40, 50, 60, 70, 80, 90, 100, 116, 130, 150):
        b = gg // 2 - 1
        if b > GMAX: continue
        pc = []
        for c in range(3):
            pc.append(sum(D['hist'][c][b:]) / cls_tot[c] if cls_tot[c] else float('nan'))
        P(f"  {gg:>4} {surv[b]:>10.3e} {geo[b]:>11.3e} {surv[b]/geo[b] if geo[b] > 0 else float('nan'):>6.3f} {haz[b]:>11.3e} {surv[b]/haz[b] if haz[b] > 0 else float('nan'):>6.3f} | " + ' '.join(f"{v:.3e}" for v in pc))
    # effectieve staarthelling: fit ln P(gat ≥ g) = a − λ g over g ∈ [40, 100] waar P > 0
    pts = [(2 * (b + 1), math.log(surv[b])) for b in range(19, 50) if surv[b] > 0]
    n = len(pts); mx = sum(x for x, y in pts) / n; my = sum(y for x, y in pts) / n
    lam = -sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, y in pts)
    pts2 = [(2 * (b + 1), math.log(haz[b])) for b in range(19, 50)]
    n2 = len(pts2); mx2 = sum(x for x, y in pts2) / n2; my2 = sum(y for x, y in pts2) / n2
    lam2 = -sum((x - mx2) * (y - my2) for x, y in pts2) / sum((x - mx2) ** 2 for x, y in pts2)
    P(f"  staarthelling (g = 40..100): gemeten λ = {lam:.5f} per eenheid g, geometrisch ρ/2 = {rho/2:.5f} (verh. {lam/(rho/2):.3f}), hazard-model {lam2:.5f} (verh. {lam2/(rho/2):.3f})")
    # klasse-effect: gemiddeld gat per klasse
    for c in range(3):
        mg = sum(2 * (b + 1) * D['hist'][c][b] for b in range(GMAX)) / max(1, cls_tot[c])
        P(f"  klasse prev ≡ {c} (mod 3): {cls_tot[c]} gaten, gemiddeld gat {mg:.2f}, P(gat = 2) = {D['hist'][c][0]/cls_tot[c]:.3f}, P(gat ≥ 40) = {sum(D['hist'][c][19:])/cls_tot[c]:.2e}")
P("\nLezing. De staart is op g ≳ 20 exponentieel met een helling die boven ρ/2 ligt (de 'uitsluiting' bij kleine g drukt de massa naar kleinere gaten: minder kans op lange gaten),")
P("en het hazard-model met g(h) vangt het korte-afstandsgedrag (g ≤ 20) maar niet de volledige staart: de renewal-aanname (onafhankelijke tussenposities) is te grof. Per klasse: na m ≡ 1 (mod 3)")
P("moet m+2 een 3-voud zijn (3·priem, zeldzaam), dus P(gat = 2) is daar veel kleiner en het gemiddelde gat groter; de staart zelf (g ≥ 40) verschilt per klasse weinig: de 3-voud-structuur")
P("zit in de kop van de verdeling, niet in de staart. Decades 5–6 niet geanalyseerd (segmentbreedte 8,4·10⁶ > decade); paren over segmentgrenzen (≤ 100 per 4,2·10⁶) verwaarloosd.")
P(f"\nrekentijd analyse {time.time()-t0:.1f} s (zeef apart, zie kop)")
open('results/r26_07.txt', 'w').write('\n'.join(out) + '\n')
