"""31-26 Hilbert-kromme orde 7 (128×128): n op positie d2xy(n); priem zwart, lijst kleur(p), overige oneven lichtgrijs."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C; import r31_hl as H
def d2xy(orde, d):
    """Hilbert 1891; standaard iteratieve afbeelding index → (x,y) op een 2^orde-raster."""
    x = y = 0; s = 1; t = d
    while s < (1 << orde):
        rx = 1 & (t // 2); ry = 1 & (t ^ rx)
        if ry == 0:
            if rx == 1: x = s - 1 - x; y = s - 1 - y
            x, y = y, x
        x += s * rx; y += s * ry; t //= 4; s *= 2
    return x, y
NN = C.mN
pos = {}
for n in range(0, NN + 1): pos[d2xy(7, n)] = n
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
C.tweeluik('3126_hilbert', teken, (0, 128, 0, 128), (0, 32, 0, 32), r_uit=1, r_in=4)
oo4 = H.buurparen(pos, C.PRS)[0]
# pariteit van n = dambordkleur (x+y) mod 2: oneven cellen raken elkaar nooit zijdelings → diagonale buren tellen
oo, pp, hl, onafh, dd = H.buurparen(pos, C.PRS, ((1, 1), (1, -1)))
print(f'zijdelingse oneven-oneven buurparen: {oo4}; pariteit = (x+y) mod 2 voor alle cellen: {all((x + y) % 2 == n % 2 for (x, y), n in pos.items())}')
nodd = sum(1 for n in pos.values() if n % 2 and n > 2); npr = len(C.PR)
print(f'cellen {len(pos)}; diagonale oneven-oneven buurparen {oo}, priem-priem {pp}; verwacht: onafhankelijk (globaal) {oo*(npr/nodd)*((npr-1)/(nodd-1)):.1f}, onafhankelijk (lokale dichtheid) {onafh:.1f}, Hardy–Littlewood {hl:.1f}')
print(f'ratio priem-priem/HL = {pp/hl:.3f}, /onafh-lokaal = {pp/onafh:.3f}; buurverschillen |n−m| top 8: {dd.most_common(8)}; verschillende d: {len(dd)}')
