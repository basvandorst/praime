"""31-27 Z-order (Morton 1966): n ≤ 15 689 op (even bits, oneven bits) van n; 128×128."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C; import r31_hl as H
def deinterleave(n):
    x = y = 0
    for i in range(7):
        x |= ((n >> (2 * i)) & 1) << i; y |= ((n >> (2 * i + 1)) & 1) << i
    return x, y
NN = C.mN
pos = {deinterleave(n): n for n in range(0, NN + 1)}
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
C.tweeluik('3127_zorder', teken, (0, 128, 0, 128), (0, 32, 0, 32), r_uit=1, r_in=4)
oo, pp, hl, onafh, dd = H.buurparen(pos, C.PRS)
nodd = sum(1 for n in pos.values() if n % 2 and n > 2); npr = len(C.PR)
print(f'cellen {len(pos)}; oneven-oneven buurparen {oo}, priem-priem {pp}; verwacht: onafhankelijk (globaal) {oo*(npr/nodd)*((npr-1)/(nodd-1)):.1f}, onafhankelijk (lokale dichtheid) {onafh:.1f}, Hardy–Littlewood {hl:.1f}')
print(f'ratio priem-priem/HL = {pp/hl:.3f}, /onafh-lokaal = {pp/onafh:.3f}; buurverschillen |n−m| top 8: {dd.most_common(8)}; verschillende d: {len(dd)}')
# kolommen: x = even bits; oneven n ↔ x oneven; kolomdichtheid van priemen per x
from collections import Counter
kol = Counter(x for (x, y), n in pos.items() if n in C.PRS)
print('priemen per kolom (alleen oneven x): min', min(kol[x] for x in range(1, 128, 2)), 'max', max(kol[x] for x in range(1, 128, 2)), 'gem', npr / 64)
