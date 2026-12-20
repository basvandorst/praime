"""31-09 Hardy–Littlewood 1923 (vermoeden B / k-tupels): aantal priemparen (p, p+h) met p+h ≤ x, gedeeld door
2 C₂ li₂(x), als raster (h, x). De overblijvende kolomhelderheid is de singuliere reeks Π_{p|h, p>2} (p−1)/(p−2):
h ≡ 0 mod 6 dubbel, 30 | h nog eens ×4/3 enz. Daaronder hetzelfde voor paren van lijstgetallen (m, m+h)."""
import math, time, sys
from bisect import bisect_right
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time(); mN = C.mN; C2 = 0.6601618158468696
P = [2] + C.PR; PS = set(P); Sm = [r[2] for r in C.S]; SS = set(Sm)
HMAX = 600; H = list(range(2, HMAX + 1, 2)); RIJEN = 60
XS = [mN * (i + 1) / RIJEN for i in range(RIJEN)]
def li2(x, n=4000):
    """∫_2^x dt / ln² t (Simpson)."""
    a = 2.0; h = (x - a) / n; f = lambda t: 1 / math.log(t) ** 2
    return h / 3 * (f(a) + f(x) + 4 * sum(f(a + i * h) for i in range(1, n, 2)) + 2 * sum(f(a + i * h) for i in range(2, n, 2)))
LI2 = [li2(x) for x in XS]
def sing(h):
    s = 1.0; m = h
    while m % 2 == 0: m //= 2
    while m > 1:
        p = C.spf[m]; s *= (p - 1) / (p - 2)
        while m % p == 0: m //= p
    return s
def tel(ns, nset):
    """Per h: gesorteerde lijst van bovenste partners n+h ∈ ns; telling per rij via bisect."""
    out = {}
    for h in H:
        tops = [n + h for n in ns if n + h in nset]; out[h] = [bisect_right(tops, x) for x in XS]
    return out
TP = tel(P, PS); TS = tel(Sm, SS)
# normeringen: priemen door 2 C2 li2(x) (singuliere reeks blijft zichtbaar); lijst door het rijgemiddelde over h
NP = {h: [TP[h][i] / (2 * C2 * LI2[i]) for i in range(RIJEN)] for h in H}
gemS = [sum(TS[h][i] for h in H) / len(H) for i in range(RIJEN)]
NS = {h: [TS[h][i] / gemS[i] if gemS[i] else 0 for i in range(RIJEN)] for h in H}
# metingen bij x = mN
ratio = [TP[h][-1] / (2 * C2 * sing(h) * LI2[-1]) for h in H]
mu = sum(ratio) / len(ratio); sd = math.sqrt(sum((r - mu) ** 2 for r in ratio) / len(ratio))
tw = TP[2][-1]; tw_hl = 2 * C2 * LI2[-1]
def gem(T, cond): v = [T[h][-1] for h in H if cond(h)]; return sum(v) / len(v)
print(f'priemparen tot {mN}: tweelingen {tw} (HL: {tw_hl:.1f}, verhouding {tw/tw_hl:.3f}); over h ≤ {HMAX}: gem. telling/HL = {mu:.3f} ± {sd:.3f}')
print(f'6 | h tegen 6 ∤ h: priemen {gem(TP, lambda h: h % 6 == 0)/gem(TP, lambda h: h % 6):.3f} (HL: 2,000); lijst {gem(TS, lambda h: h % 6 == 0)/gem(TS, lambda h: h % 6):.3f}')
print(f'30 | h tegen 6 | h, 5 ∤ h: priemen {gem(TP, lambda h: h % 30 == 0)/gem(TP, lambda h: h % 6 == 0 and h % 5):.3f} (HL: 1,333); lijst {gem(TS, lambda h: h % 30 == 0)/gem(TS, lambda h: h % 6 == 0 and h % 5):.3f}')
print(f'lijstparen op afstand 2: {TS[2][-1]}, 4: {TS[4][-1]}, 6: {TS[6][-1]}, 30: {TS[30][-1]}; gemiddeld over h: {gemS[-1]:.1f}')
ROOD = (214, 39, 40); BLAUW = (31, 119, 180)
def kl(v, schaal=1.0):
    """1 = wit, > 1 rood, < 1 blauw; schaal = afwijking die vol kleurt."""
    f = min(abs(v - 1) / schaal, 1.0); c = ROOD if v > 1 else BLAUW
    return tuple(int(255 + (ci - 255) * f) for ci in c)
def raster(img, Y0, Y1, box, N, schaal, voorsp=None):
    ha, hb, xa, xb = box
    A = Paneel(img, 0, Y0, 900, Y1, ha - 1, hb + 1, xa, xb)
    for h in H:
        if h < ha or h > hb: continue
        for i in range(RIJEN):
            x0 = XS[i] - mN / RIJEN
            if x0 + mN / RIJEN < xa or x0 > xb: continue
            A.vak(h - 1, x0, 2, mN / RIJEN, kl(N[h][i], schaal))
    if voorsp:                                   # strook bovenaan: voorspelde singuliere reeks
        dy = (xb - xa) * 0.06
        for h in H:
            if ha <= h <= hb: A.vak(h - 1, xb - dy, 2, dy, kl(voorsp(h), schaal))
        A.lijn(ha - 1, xb - dy, hb + 1, xb - dy, C.ZWART)
    A.xas(100 if hb - ha > 200 else 10); A.rand(); return A
box_uit = (2, HMAX, 0, mN); box_in = (2, 90, 0, mN)
img = C.Img(900, 900); A = raster(img, 0, 450, box_uit, NP, 1.0); raster(img, 450, 900, box_uit, NS, 0.25); A.kader(*box_in); img.save(C.OUT + '3109_hardylittlewood_uit.png')
img = C.Img(900, 900); raster(img, 0, 450, box_in, NP, 1.0, sing); raster(img, 450, 900, box_in, NS, 0.25); img.save(C.OUT + '3109_hardylittlewood_in.png')
print('tijd', round(time.time() - t0, 1), 's')
