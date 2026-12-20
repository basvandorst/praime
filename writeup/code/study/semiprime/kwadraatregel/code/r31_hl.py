"""Hulp voor 31-25/26/27: priem-buurparen in een celraster tegen Hardy–Littlewood (1923) en tegen onafhankelijkheid."""
import math
from collections import Counter
C2 = 0.6601618158
def S_HL(d):
    """Singuliere reeks S(d) voor priemparen (n, n+d), d even: 2C₂ Π_{p|d, p>2} (p−1)/(p−2)."""
    if d % 2: return 0.0
    s = 2 * C2
    while d % 2 == 0: d //= 2
    pp = 3
    while d > 1:
        if d % pp == 0:
            s *= (pp - 1) / (pp - 2)
            while d % pp == 0: d //= pp
        pp += 2
        if pp * pp > d and d > 1: s *= (d - 1) / (d - 2); break
    return s
def buurparen(pos, PRS, richtingen=((1, 0), (0, 1))):
    """pos: (x,y) -> n. Telt oneven-oneven 4-buurparen, priem-priem paren, HL-verwachting en onafhankelijkheidsverwachting."""
    oo = pp = 0; hl = onafh = 0.0; dd = Counter()
    for (x, y), n in pos.items():
        if n % 2 == 0 or n < 3: continue
        for dx, dy in richtingen:
            m = pos.get((x + dx, y + dy))
            if m and m % 2 and m > 2:
                oo += 1; pp += (n in PRS) and (m in PRS); d = abs(n - m); dd[d] += 1
                ln = math.log(n) * math.log(m); hl += 2 * S_HL(d) / ln; onafh += 4 / ln
    return oo, pp, hl, onafh, dd
