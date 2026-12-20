"""Test: welke kleine verandering van de assen zet de reeks (volgorde m) op één rechte lijn?
Maat: R² van de eerste hoofdcomponent (1 = alle punten exact op één lijn), voor (a) pad 101 punten, (b) de 1807 lijstpunten,
(c) de 7 puzzelrijen, plus (d) monotoon: aandeel stappen van het pad met x strikt stijgend, (e) niveaulijn m = 533 recht?"""
import json, math
D = sorted(json.load(open('results/lijst_13861.json'))['rows'], key=lambda r: r[2])
L = [r for r in D if r[5] == 0]
PUZ = [r for r in D if r[2] in (15, 21, 39, 65, 91, 115, 209)]
PR = sorted({r[3] for r in D} | {r[4] for r in D}); IDX = {p: i + 1 for i, p in enumerate(PR)}
rank = {r[2]: i for i, r in enumerate(D)}
th = lambda r: 0.5 * math.log(r[4] / r[3])
T = {
 'T1  (b, a)                  basis': lambda r: (r[1], r[0]),
 'T2  (b², a²)                assen kwadrateren': lambda r: (r[1]**2, r[0]**2),
 'T3  (ln p, ln q)            log-assen op p,q': lambda r: (math.log(r[3]), math.log(r[4])),
 'T4  (√m, θ)                 Minkowski-pool, θ=½ln(q/p)': lambda r: (math.sqrt(r[2]), th(r)),
 'T5  (ln m, ln(q/p))         schaalvrij paneel': lambda r: (math.log(r[2]), math.log(r[4]/r[3])),
 'T6  (√m, a)                 wortel van m tegen a': lambda r: (math.sqrt(r[2]), r[0]),
 'T7  (m, a²)                 m tegen a²': lambda r: (r[2], r[0]**2),
 'T8  (⌈√m⌉, a)               Fermat-start tegen a': lambda r: (math.ceil(math.sqrt(r[2])), r[0]),
 'T9  (π(p), π(q))            priemindex-rooster': lambda r: (IDX[r[3]], IDX[r[4]]),
 'T10 (rang in lijst, a)      volgnummer tegen a': lambda r: (rank[r[2]], r[0]),
 'T11 (a, m/a)                a tegen m/a': lambda r: (r[0], r[2]/r[0]),
 'T12 (b²/m, a²/m)            genormaliseerd (tautologie)': lambda r: (r[1]**2/r[2], r[0]**2/r[2]),
 'T13 (ln m, a/√m)            cosh θ': lambda r: (math.log(r[2]), r[0]/math.sqrt(r[2])),
 'T14 (m, d)                  m tegen Fermat-afstand': lambda r: (r[2], r[0]-math.ceil(math.sqrt(r[2]))),
 'T15 (b, p)                  b tegen kleinste priem': lambda r: (r[1], r[3]),
 'T16 (ln m, θ²)              m-log tegen kwadraat hoek': lambda r: (math.log(r[2]), th(r)**2),
}
def r2(pts):
    n = len(pts); mx = sum(p[0] for p in pts)/n; my = sum(p[1] for p in pts)/n
    sxx = sum((p[0]-mx)**2 for p in pts); syy = sum((p[1]-my)**2 for p in pts); sxy = sum((p[0]-mx)*(p[1]-my) for p in pts)
    tot = sxx + syy
    if tot == 0: return 1.0
    lam = (sxx+syy)/2 + math.sqrt(((sxx-syy)/2)**2 + sxy**2)
    return lam / tot
def mono(pts): return sum(1 for i in range(len(pts)-1) if pts[i+1][0] > pts[i][0]) / (len(pts)-1)
def niveau(f):   # punten op de hyperbool m = 533 (b = 1..85, a = sqrt(533+b²)), als 'virtuele rijen'
    pts = []
    for b in range(1, 86):
        a = math.sqrt(533 + b*b); p = a - b; q = a + b
        try: pts.append(f([a, b, 533.0, p, q, 1]))
        except Exception: return float('nan')
    return r2(pts)
# T9/T10 need integer p: niveau not defined → nan
print('%-58s %7s %7s %7s %7s %7s' % ('transformatie', 'pad101', 'lijst', 'puzzel', 'mono', 'niveau'))
res = []
for naam, f in T.items():
    try: nv = niveau(f)
    except Exception: nv = float('nan')
    row = (naam, r2([f(r) for r in D[:101]]), r2([f(r) for r in L]), r2([f(r) for r in PUZ]), mono([f(r) for r in D[:101]]), nv)
    res.append(row); print('%-58s %7.3f %7.3f %7.3f %7.3f %7.3f' % row)
json.dump(res, open('results/assen_test.json', 'w'))

# --- schaalvrije maat: |correlatie| (1 = exact op één rechte lijn, 0 = geen lijn) en loodrechte restspreiding na standaardisatie
def corr(pts):
    n=len(pts); mx=sum(p[0] for p in pts)/n; my=sum(p[1] for p in pts)/n
    sxx=sum((p[0]-mx)**2 for p in pts); syy=sum((p[1]-my)**2 for p in pts); sxy=sum((p[0]-mx)*(p[1]-my) for p in pts)
    return abs(sxy)/math.sqrt(sxx*syy) if sxx>0 and syy>0 else 1.0
print('\nschaalvrij: |ρ| (1 = exact één rechte lijn)')
print('%-58s %7s %7s %7s' % ('transformatie','pad101','lijst','puzzel'))
res2=[]
for naam,f in T.items():
    row=(naam,corr([f(r) for r in D[:101]]),corr([f(r) for r in L]),corr([f(r) for r in PUZ])); res2.append(row); print('%-58s %7.3f %7.3f %7.3f'%row)
json.dump(res2, open('results/assen_test_corr.json','w'))
