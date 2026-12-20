"""Ronde 20, idee 3: collineariteitscensus voor de makerrijen. Hoeveel as-paren (X(a,b),Y(a,b)) uit de grammatica van ronde 19.3
leggen de 5 makerrijen (en de 7 rijen) exact of op 1 % na op een rechte, tegenover willekeurige vijftallen uit het veld van dezelfde grootte?"""
import sys, math, time, random
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
L = math.log; SQ = math.sqrt
E = [
 ('b', lambda a,b: b), ('a', lambda a,b: a), ('p=a-b', lambda a,b: a-b), ('q=a+b', lambda a,b: a+b),
 ('b^2', lambda a,b: b*b), ('a^2', lambda a,b: a*a), ('p^2', lambda a,b: (a-b)**2), ('q^2', lambda a,b: (a+b)**2),
 ('b^3', lambda a,b: b**3), ('a^3', lambda a,b: a**3), ('sqrt b', lambda a,b: SQ(b)), ('sqrt a', lambda a,b: SQ(a)),
 ('ln b', lambda a,b: L(b)), ('ln a', lambda a,b: L(a)), ('ln p', lambda a,b: L(a-b)), ('ln q', lambda a,b: L(a+b)),
 ('ab', lambda a,b: a*b), ('a^2+b^2', lambda a,b: a*a+b*b), ('a/b', lambda a,b: a/b), ('b/a', lambda a,b: b/a),
 ('q/p', lambda a,b: (a+b)/(a-b)), ('ln(q/p)', lambda a,b: L((a+b)/(a-b))), ('a^2/b', lambda a,b: a*a/b), ('b^2/a', lambda a,b: b*b/a),
 ('a-b^2', lambda a,b: a-b*b), ('2ab', lambda a,b: 2*a*b), ('sqrt(ab)', lambda a,b: SQ(a*b)), ('1/b', lambda a,b: 1/b), ('1/a', lambda a,b: 1/a),
 ('a^4', lambda a,b: a**4), ('b^4', lambda a,b: b**4), ('p*q^2', lambda a,b: (a-b)*(a+b)**2), ('a^2 b', lambda a,b: a*a*b),
 ('exp(b/a)', lambda a,b: math.exp(b/a)), ('a ln a', lambda a,b: a*L(a)), ('b ln b', lambda a,b: b*L(b) if b > 0 else 0),
 ('a+b^2', lambda a,b: a+b*b), ('a^2-a', lambda a,b: a*a-a), ('b^2+b', lambda a,b: b*b+b), ('(a-b)^2+(a+b)', lambda a,b: (a-b)**2+(a+b)),
]
D = veld(); Dm = sorted(D, key=lambda r: r[2])
MAKER = [(4,1),(5,2),(8,5),(9,4),(10,3)]; ZEVEN = MAKER + [(14,9),(15,4)]
# functionele paren (Y functie van X op het veld, of X van Y) uitsluiten: die zijn altijd 'collineair' als de kromme toevallig lineair is, maar vooral triviaal
def functioneel(fx, fy):
    d = {}
    for r in D[:3000]:
        x = round(fx(r[0], r[1]), 9); y = round(fy(r[0], r[1]), 9)
        if x in d and d[x] != y: return False
        d[x] = y
    return True
paren = []
for i, (nx, fx) in enumerate(E):
    for j, (ny, fy) in enumerate(E):
        if i < j:
            if functioneel(fx, fy) or functioneel(fy, fx): continue
            paren.append((nx, ny, fx, fy))
pr(f"# Ronde 20 idee 3: collineariteitscensus; {len(paren)} ongeordende as-paren uit {len(E)} uitdrukkingen (functionele paren zoals (a, a^2) uitgesloten)")
STD = False
def w_van(pts):
    try:
        if STD:
            xs=[q[0] for q in pts]; ys=[q[1] for q in pts]; rx=max(xs)-min(xs); ry=max(ys)-min(ys)
            if rx == 0 or ry == 0: return float('nan')
            pts=[((x-min(xs))/rx,(y-min(ys))/ry) for x,y in pts]
        w, r = band(pts)
    except Exception: return float('nan')
    return w
def tel(punten, drempels=(1e-9, 1e-3, 1e-2)):
    ws = []
    for nx, ny, fx, fy in paren:
        pts = [(fx(a,b), fy(a,b)) for a, b in punten]
        ws.append(w_van(pts))
    return [sum(1 for w in ws if w == w and w < d) for d in drempels], ws
dr = (1e-9, 1e-3, 1e-2)
tm, wm = tel(MAKER, dr); t7, w7 = tel(ZEVEN, dr)
pr(f"Makerrijen (5): aantal paren met strookbreedte w < 1e-9 / 1e-3 / 1e-2: {tm}")
pr(f"Zeven rijen:    {t7}")
pr("Beste paren voor de makerrijen (kleinste w):")
for k in sorted(range(len(paren)), key=lambda k: wm[k] if wm[k] == wm[k] else 9)[:12]:
    pr(f"   ({paren[k][0]}, {paren[k][1]})  w5={wm[k]:.2e}  w7={w7[k]:.2e}")
# baseline: willekeurige vijftallen uit stippen van dezelfde grootte (m <= 250: eerste stippen), en uit m <= 100
rng = random.Random(3)
for MMAX, label in ((100, 'm <= 100'), (250, 'm <= 250'), (1000, 'm <= 1000')):
    pool = [(r[0], r[1]) for r in Dm if r[2] <= MMAX]
    T = 300 if MMAX < 1000 else 200
    tellingen = []
    for _ in range(T):
        s = rng.sample(pool, 5); tellingen.append(tel(s, dr)[0])
    for di, d in enumerate(dr):
        vals = sorted(t[di] for t in tellingen); gem = sum(vals)/len(vals)
        perc = sum(1 for v in vals if v >= tm[di]) / len(vals)
        pr(f"  toeval {label} ({len(pool)} stippen, {T} vijftallen), drempel {d:g}: gemiddeld {gem:.2f}, max {vals[-1]}, P(toeval >= maker {tm[di]}) = {perc:.3f}")
    pr(f"  tijd tot nu {time.time()-t0:.1f} s")
pr("\n=== Schaal-eerlijke herhaling: beide assen eerst naar bereik 1 (voorkomt dat een a^4-as met een ver punt de strook 'smal' maakt)")
STD = True
tm2, wm2 = tel(MAKER, dr); t72, w72 = tel(ZEVEN, dr)
pr(f"Makerrijen (5), w_std < 1e-9 / 1e-3 / 1e-2: {tm2};  zeven rijen: {t72}")
for k in sorted(range(len(paren)), key=lambda k: wm2[k] if wm2[k] == wm2[k] else 9)[:6]:
    pr(f"   ({paren[k][0]}, {paren[k][1]})  w_std5={wm2[k]:.2e}  w_std7={w72[k]:.2e}")
for MMAX, label in ((100, 'm <= 100'), (250, 'm <= 250')):
    pool = [(r[0], r[1]) for r in Dm if r[2] <= MMAX]; T = 200; tellingen = [tel(rng.sample(pool, 5), dr)[0] for _ in range(T)]
    for di, d in enumerate(dr):
        vals = sorted(t[di] for t in tellingen); gem = sum(vals)/len(vals); perc = sum(1 for v in vals if v >= tm2[di]) / len(vals)
        pr(f"  toeval {label}, drempel {d:g}: gemiddeld {gem:.2f}, max {vals[-1]}, P(toeval >= maker {tm2[di]}) = {perc:.3f}")
STD = False
pr("\nDe exacte collineariteiten (w < 1e-9) van de makerrijen, met formule-controle:")
for k in range(len(paren)):
    if wm[k] == wm[k] and wm[k] < 1e-9:
        nx, ny, fx, fy = paren[k]; pts = [(fx(a,b), fy(a,b)) for a, b in MAKER]
        (x0,y0),(x1,y1) = pts[0], pts[1]; sl = (y1-y0)/(x1-x0) if x1 != x0 else float('inf'); ic = y0 - sl*x0
        pr(f"   ({nx}, {ny}): y = {sl:.6g} x + {ic:.6g}; op de 7 rijen w7 = {w7[k]:.2e}")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r20_03.txt', 'w').write('\n'.join(out) + '\n')
