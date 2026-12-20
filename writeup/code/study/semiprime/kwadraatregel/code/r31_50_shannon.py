"""Ronde 31.50: Shannon-raster: lokale entropie van 3×3-blokken in het (a,b)-veld (bezet/leeg). Ruwe entropie H(k/9) per cel
tegen de entropie gegeven de restklassen mod 2, 3, 5 (alleen toegestane cellen tellen mee). Shannon 1948."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
PUNT = {(r[0], r[1]) for r in C.S}
AM = 126                                                     # bulk van het veld; daarbuiten alleen de dunne rijen p = 3, 5, 7
def h(x): return 0.0 if x <= 0 or x >= 1 else -(x * math.log2(x) + (1 - x) * math.log2(1 - x))
def veld_ok(a, b):                                           # cel kan überhaupt een lijstgetal dragen (zonder restklassen)
    return b >= 1 and a - b >= 3 and (a - b) * (a + b) <= C.mN
def toegestaan(a, b):                                        # restklassen mod 2, 3, 5: p = a−b en q = a+b niet deelbaar door 2, 3, 5 tenzij gelijk eraan
    if not veld_ok(a, b) or (a + b) % 2 == 0: return False
    p, q = a - b, a + b
    for l in (3, 5):
        if (p % l == 0 and p != l) or (q % l == 0 and q != l): return False
    return True
B = 3
blok = {}
for i in range(0, AM, B):
    for j in range(0, AM, B):
        cel = [(a, b) for a in range(i, i + B) for b in range(j, j + B)]
        nv = sum(1 for c in cel if veld_ok(*c)); nt = sum(1 for c in cel if toegestaan(*c)); k = sum(1 for c in cel if c in PUNT)
        if nv == 0: continue
        H_ruw = nv * h(k / nv); H_cond = nt * h(k / nt) if nt else 0.0        # bits per blok
        blok[(i, j)] = (nv, nt, k, H_ruw, H_cond)
tot_ruw = sum(v[3] for v in blok.values()); tot_cond = sum(v[4] for v in blok.values())
nv_tot = sum(v[0] for v in blok.values()); nt_tot = sum(v[1] for v in blok.values()); k_tot = sum(v[2] for v in blok.values())
print(f'bulk a,b < {AM}: {nv_tot} veldcellen, {nt_tot} toegestaan (mod 2,3,5), {k_tot} bezet')
print(f'globale entropie: H(ρ) = {nv_tot * h(k_tot / nv_tot):.0f} bits ruw, {nt_tot * h(k_tot / nt_tot):.0f} bits gegeven restklassen')
print(f'som lokale blok-entropieën: {tot_ruw:.0f} bits ruw, {tot_cond:.0f} bits gegeven restklassen → {100 * (1 - tot_cond / tot_ruw):.1f} % van de lokale informatie is restklasse')
print(f'bits per bezet punt: ruw {tot_ruw / k_tot:.2f}, gegeven restklassen {tot_cond / k_tot:.2f}; log2 van het aantal toegestane cellen per punt = {math.log2(nt_tot / k_tot):.2f}')
# waar zit de resterende informatie: gemiddelde H_cond per blok in drie banden van p = a−b
for lo, hi in ((3, 20), (20, 50), (50, 126)):
    bl = [v for (i, j), v in blok.items() if lo <= i - j < hi and v[1] > 0]
    if bl: print(f'  p-band [{lo},{hi}): {len(bl)} blokken, gemiddeld H_cond = {sum(v[4] for v in bl) / len(bl):.2f} bits/blok, bezetting van toegestane cellen = {sum(v[2] for v in bl) / sum(v[1] for v in bl):.3f}')
# eerlijker lokaal: 9×9-blokken (3×3 blokken bevatten 0–2 toegestane cellen, dan is h(k/n_t) bijna altijd 0: vertekening omlaag)
for BB in (9, 18):
    r9 = c9 = 0.0
    for i in range(0, AM, BB):
        for j in range(0, AM, BB):
            cel = [(a, b) for a in range(i, i + BB) for b in range(j, j + BB)]
            nv = sum(1 for c in cel if veld_ok(*c)); nt = sum(1 for c in cel if toegestaan(*c)); k = sum(1 for c in cel if c in PUNT)
            if nv: r9 += nv * h(k / nv)
            if nt: c9 += nt * h(k / nt)
    print(f'{BB}×{BB}-blokken: {r9:.0f} bits ruw, {c9:.0f} bits gegeven restklassen → {100 * (1 - c9 / r9):.1f} % restklasse, {c9 / k_tot:.2f} bits per punt over')
RO = (214, 39, 40)
def grijs(t):
    t = max(0.0, min(1.0, t)); return (int(250 - 230 * t), int(250 - 230 * t), int(248 - 220 * t))
def teken(v, r):
    fijn = v.x1 - v.x0 < 40
    for (i, j), (nv, nt, k, Hr, Hc) in blok.items():
        if fijn: v.vak(i, j, B, B, grijs(Hc / 9 / 0.5))
        else: v.vak(i, j, B, B, grijs(Hr / 9))               # 1 bit/cel vult de schaal (k = 1 → 0,50, k = 2 → 0,76, k = 4 → 0,99)
    if fijn:
        for a in range(int(v.x0), int(v.x1) + 1):
            for b in range(int(v.y0), int(v.y1) + 1):
                if not veld_ok(a, b): continue
                if (a, b) in PUNT: v.vak(a + .15, b + .15, .7, .7, RO)
                elif toegestaan(a, b): v.vak(a + .3, b + .3, .4, .4, (120, 170, 220))
                else: v.vak(a + .42, b + .42, .16, .16, (150, 150, 150))
        for i in range(0, AM, B): v.lijn(i, v.y0, i, v.y1, C.WIT); v.lijn(v.x0, i, v.x1, i, C.WIT)
    else:
        for a, b in PUNT:
            if a < AM: v.stip(a, b, 0.5, RO)
C.tweeluik('3150_shannon', teken, (0, AM, 0, AM), (30, 54, 6, 30), W=900, H=900, r_uit=0.5, r_in=3)
print('klaar', round(time.time() - T0, 2), 's')
