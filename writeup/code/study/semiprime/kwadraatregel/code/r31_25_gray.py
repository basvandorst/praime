"""31-25 Gray-code-raster: g = n XOR (n>>1), x = lage 7 bits van g, y = hoge 7 bits; n ≤ 15 689."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
NN = C.mN
def gray(n): return n ^ (n >> 1)
pos = {}
for n in range(1, NN + 1):
    g = gray(n); pos[(g & 127, g >> 7)] = n
def kleur_n(n):
    if n in C.PRS or n == 2: return C.ZWART
    if n in C.SEMD: return C.kleur(C.SEMD[n][3])
    return C.LICHT if n % 2 else None
def teken(v, r):
    for (x, y), n in pos.items():
        c = kleur_n(n)
        if c: v.vak(x, y, 1, 1, c)
    if r > 3:
        for (x, y), n in pos.items():
            if v.binnen(x + .5, y + .5) and n % 2: v.tekst(x + .08, y + .9, str(n), (90, 90, 90) if kleur_n(n) == C.LICHT else C.WIT, 1)
C.tweeluik('3125_gray', teken, (0, 128, 0, 128), (0, 32, 0, 32), r_uit=1, r_in=4)
# meting: priem-buurparen (4-buren) tegen verwachting bij toevallige verdeling van de priemen over de oneven cellen
def buurtelling(pos, isP):
    oo = 0; pp = 0
    for (x, y), n in pos.items():
        if n % 2 == 0: continue
        for dx, dy in ((1, 0), (0, 1)):
            m = pos.get((x + dx, y + dy))
            if m and m % 2: oo += 1; pp += isP(n) and isP(m)
    return oo, pp
nodd = sum(1 for n in pos.values() if n % 2); npr = len(C.PR)
oo, pp = buurtelling(pos, lambda n: n in C.PRS)
verw = oo * (npr / nodd) * ((npr - 1) / (nodd - 1))
# Hardy–Littlewood (1923): #(n, n+d beide priem) ~ S(d) N/ln²N, S(d) = 2C₂ Π_{p|d, p>2} (p−1)/(p−2); per oneven-oneven paar 2S(d)/(ln n ln m)
C2 = 0.6601618158
def S_HL(d):
    s = 2 * C2; d //= 2
    while d % 2 == 0: d //= 2
    pp = 3
    while d > 1:
        if d % pp == 0:
            s *= (pp - 1) / (pp - 2)
            while d % pp == 0: d //= pp
        pp += 2
    return s
def verwachting(pos):
    hl = 0; onafh = 0
    from collections import Counter; dd = Counter()
    for (x, y), n in pos.items():
        if n % 2 == 0: continue
        for dx, dy in ((1, 0), (0, 1)):
            m = pos.get((x + dx, y + dy))
            if m and m % 2 and n > 2 and m > 2:
                hl += 2 * S_HL(abs(n - m)) / (math.log(n) * math.log(m)); onafh += 4 / (math.log(n) * math.log(m)); dd[abs(n - m)] += 1
    return hl, onafh, dd
hl, onafh, dd = verwachting(pos)
print(f'HL-verwachting priem-priem buurparen {hl:.1f}, lokale-dichtheid-onafhankelijk {onafh:.1f}; buurverschillen |n−m| (top 6): {dd.most_common(6)}')
print(f'oneven-oneven buurparen {oo}, waarvan priem-priem {pp}, verwacht {verw:.1f} (ratio {pp/verw:.3f}, σ≈{verw**.5:.1f})')
# kolomtelling: welke x (lage 7 Gray-bits) dragen de meeste priemen?
from collections import Counter
kol = Counter(x for (x, y), n in pos.items() if n in C.PRS)
print('priemen per kolom: min', min(kol.values()), 'max', max(kol.values()), 'gem', npr / 128)
# Gray-pariteit: bit0(g) = bit0(n) xor bit1(n): oneven n zitten in kolommen met afwisselende bit0
print('kolommen met priemen, aantal kolommen zonder priem:', sum(1 for x in range(128) if kol[x] == 0))
