"""Ronde 31.47: racetrack — π(x) − li(x) (Littlewood 1914: wisselt oneindig vaak van teken; Skewes 1933: eerste keer < 10^10^10^34)
en S(x) − hoofdterm met hoofdterm (x/ln x)(ln ln x + 0,2615 − ½) (Landau 1909, aangepast voor oneven p<q), uit tot m_N en in tot 1000."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
EUL = 0.5772156649015329; MERT = 0.2614972128
def li(x):
    L = math.log(x); s = EUL + math.log(L); t = 1.0
    for n in range(1, 120):
        t *= L / n; s += t / n
        if t / n < 1e-14: break
    return s
def hoofd(x): return (x / math.log(x)) * (math.log(math.log(x)) + MERT - 0.5) if x > 3 else 0.0
isP = [False] * (C.mN + 1)
for i in range(2, C.mN + 1):
    if C.spf[i] == i: isP[i] = True
inS = set(r[2] for r in C.S)
pi_li = []; s_h = []; pi = 0; sc = 0
for x in range(2, C.mN + 1):
    if isP[x]: pi += 1
    if x in inS: sc += 1
    pi_li.append((x, pi - li(x))); s_h.append((x, sc - hoofd(x)))
def tekens(r):
    w = 0; vorig = 0
    for x, y in r:
        t = (y > 0) - (y < 0)
        if t and vorig and t != vorig: w += 1
        if t: vorig = t
    return w
print('π(x) − li(x): bij m_N =', round(pi_li[-1][1], 2), ' min =', round(min(y for _, y in pi_li), 2), ' max =', round(max(y for _, y in pi_li), 2), ' tekenwisselingen =', tekens(pi_li))
print('S(x) − hoofdterm: bij m_N =', round(s_h[-1][1], 2), ' min =', round(min(y for _, y in s_h), 2), ' max =', round(max(y for _, y in s_h), 2), ' tekenwisselingen =', tekens(s_h),
      ' S(m_N) =', sc, ' hoofdterm(m_N) =', round(hoofd(C.mN), 1))
# fit van de tweede-ordeconstante: S(x) ≈ (x/ln x)(ln ln x + c): kleinste kwadraten op c over x ∈ [1000, m_N]
num = den = 0.0
for x, y in s_h[998:]:
    w = x / math.log(x); c_x = (y + hoofd(x)) / w - math.log(math.log(x)); num += c_x; den += 1
print('gefitte constante c in (x/ln x)(ln ln x + c) over x ≥ 1000:', round(num / den, 4), ' (hoofdterm gebruikt', round(MERT - 0.5, 4), ')')
# relatieve schaal: beide fouten gedeeld door x/ln² x (Littlewood-orde voor priemen is √x ln ln ln x / ln x)
print('fout/(x/ln²x) bij m_N: priemen', round(pi_li[-1][1] / (C.mN / math.log(C.mN) ** 2), 3), ' lijst', round(s_h[-1][1] / (C.mN / math.log(C.mN) ** 2), 3))
print('fout/√x bij m_N: priemen', round(pi_li[-1][1] / math.sqrt(C.mN), 3), ' lijst', round(s_h[-1][1] / math.sqrt(C.mN), 3))
RO = (214, 39, 40); BL = (31, 119, 180)
def teken(v, r):
    # twee panelen boven elkaar (wereld-y 1..2 priemen, 0..1 lijst), elk met eigen schaal over het zichtbare x-bereik; nullijn zwart
    stap = max(1, int((v.x1 - v.x0) / 1800))
    for xx in range(0, int(v.x1) + 1, 1000 if v.x1 > 2000 else 100): v.lijn(xx, 0, xx, 2, C.RASTER)
    for reeks, c, basis in ((pi_li, RO, 1.0), (s_h, BL, 0.0)):
        pts = [(x, y) for x, y in reeks if v.x0 <= x <= v.x1][::stap]
        lo = min(y for _, y in pts); hi = max(y for _, y in pts); lo = min(lo, 0); hi = max(hi, 0); rng = (hi - lo) or 1
        Y = lambda y: basis + 0.06 + 0.88 * (y - lo) / rng
        tick = 10 ** int(math.log10(rng)) / 2 if rng > 5 else 1
        k = math.floor(lo / tick)
        while k * tick <= hi:
            v.lijn(v.x0, Y(k * tick), v.x1, Y(k * tick), C.RASTER); k += 1
        v.lijn(v.x0, Y(0), v.x1, Y(0), C.ZWART)
        for i in range(len(pts) - 1): v.lijn(pts[i][0], Y(pts[i][1]), pts[i + 1][0], Y(pts[i + 1][1]), c)
        v.tekst(v.x0 + (v.x1 - v.x0) * 0.01, basis + 0.99, int(hi), C.ZWART, 2)
        v.tekst(v.x0 + (v.x1 - v.x0) * 0.01, basis + 0.05, int(lo), C.ZWART, 2)
    v.lijn(v.x0, 1, v.x1, 1, (150, 150, 150))
    v.tekst(v.x1 - (v.x1 - v.x0) * 0.08, 1.99, int(v.x1), C.ZWART, 2)
C.tweeluik('3147_racetrack', teken, (0, C.mN, 0, 2), (0, 1000, 0, 2), W=900, H=600)
print('klaar', round(time.time() - T0, 2), 's')
