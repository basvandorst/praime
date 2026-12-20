"""Optimalisatie van scheidbare as-transformaties x = g(b), y = h(a) (of op p,q): maximaliseer |ρ| van het pad (volgorde m)."""
import json, math
D = sorted(json.load(open('results/lijst_13861.json'))['rows'], key=lambda r: r[2])
L = [r for r in D if r[5] == 0]; PUZ = [r for r in D if r[2] in (15, 21, 39, 65, 91, 115, 209)]
def corr(pts):
    n=len(pts); mx=sum(p[0] for p in pts)/n; my=sum(p[1] for p in pts)/n
    sxx=sum((p[0]-mx)**2 for p in pts); syy=sum((p[1]-my)**2 for p in pts); sxy=sum((p[0]-mx)*(p[1]-my) for p in pts)
    return abs(sxy)/math.sqrt(sxx*syy) if sxx>0 and syy>0 else 1.0
def pw(v, e): return math.log(v) if e == 0 else v ** e
fam = {
 'ab : x = b^α, y = a^β': lambda r, al, be: (pw(r[1], al), pw(r[0], be)),
 'pq : x = p^α, y = q^β': lambda r, al, be: (pw(r[3], al), pw(r[4], be)),
 'ba+: x = b^α, y = (a−b)^β = p^β': lambda r, al, be: (pw(r[1], al), pw(r[3], be)),
 'qb : x = b^α, y = q^β': lambda r, al, be: (pw(r[1], al), pw(r[4], be)),
}
sets = {'pad100': D[:101], 'pad1000': D[:1001], 'pad10000': D[:10001], 'lijst': L, 'puzzel': PUZ}
E = [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 3.5, 4, 5, 6]
out = []
for naam, f in fam.items():
    for sn, S in sets.items():
        best = max(((corr([f(r, al, be) for r in S]), al, be) for al in E for be in E))
        # verfijning rond het optimum
        rho, al, be = best
        for step in (0.1, 0.03, 0.01):
            verbeterd = True
            while verbeterd:
                verbeterd = False
                for da, db in ((step,0),(-step,0),(0,step),(0,-step)):
                    a2, b2 = al+da, be+db
                    if a2 <= 0 or b2 <= 0: continue
                    c = corr([f(r, a2, b2) for r in S])
                    if c > rho + 1e-9: rho, al, be, verbeterd = c, a2, b2, True
        ref2 = corr([f(r, 2, 2) for r in S]); ref1 = corr([f(r, 1, 1) for r in S])
        out.append((naam, sn, rho, al, be, ref2, ref1))
        print('%-34s %-9s beste |ρ| %.4f bij α=%.2f β=%.2f   (α=β=2: %.4f, α=β=1: %.4f)' % (naam, sn, rho, al, be, ref2, ref1))
json.dump(out, open('results/assen_optim.json', 'w'))
# strookbreedte-maat voor ab-familie: loodrechte spreiding (std van residu t.o.v. hoofdas) gedeeld door lengte langs hoofdas
def strook(pts):
    n=len(pts); mx=sum(p[0] for p in pts)/n; my=sum(p[1] for p in pts)/n
    sxx=sum((p[0]-mx)**2 for p in pts); syy=sum((p[1]-my)**2 for p in pts); sxy=sum((p[0]-mx)*(p[1]-my) for p in pts)
    lam1=(sxx+syy)/2+math.sqrt(((sxx-syy)/2)**2+sxy**2); lam2=(sxx+syy)-lam1
    return math.sqrt(max(lam2,0)/lam1)
print('\nrelatieve strookbreedte (√λ₂/λ₁) pad100, ab-familie: α=β=1: %.4f, α=β=2: %.4f, α=β=3: %.4f, α=β=4: %.4f' % tuple(strook([fam['ab : x = b^α, y = a^β'](r,e,e) for r in D[:101]]) for e in (1,2,3,4)))
