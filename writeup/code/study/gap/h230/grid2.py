"""h230: grid optimiser with the location exponent c_L carried explicitly.
per-piece cost = max(M, output size ell/M, location ell^cL) ; mu free >= 0."""
import numpy as np, json
def total(d, cL, nth=100001, nmu=2001):
    th = np.linspace(1e-9, 0.5, nth); best = None
    for mu in np.linspace(0.0, 4.0, nmu):
        lam = np.maximum((th*(d+2) - 1.0)/(d+1.0+mu), 0.0)
        per = np.maximum(np.maximum(mu, 1.0-mu), cL)*lam
        blk = np.where(lam > 0, (th - lam) + per, th)
        best = blk if best is None else np.minimum(best, blk)
    return float(best.max())          # top-dominated; z non-binding (verified in grid.py)
res={}
print('cL   d  grid        closed(C=max(1/2,cL))   |err|')
for cL in (0.0, 0.25, 0.5, 0.5455, 0.6, 0.75, 1.0):
    for d in (2,3,4,5):
        C=max(0.5,cL); closed=(2-C+C*d)/(2*(d+2-C)); g=total(d,cL)
        res[f'{cL}_{d}']={'grid':g,'closed':closed,'err':abs(g-closed)}
        print(f'{cL:<4} {d}  {g:.9f}  {closed:.9f}        {abs(g-closed):.2e}'
              + ('  BEATS 1/3' if g < 1/3-1e-9 else ('  ties' if abs(g-1/3)<1e-9 else '')))
json.dump(res, open('grid2.json','w'), indent=1)
print()
print('=> within this architecture the per-piece exponent is forced to C = max(1/2, c_L):')
print('   location free or cheap (c_L <= 1/2) gives total (d+3)/(2(2d+3));')
print('   the only complete locators (272) have c_L = 1, giving total:',
      [(d, round((2-1+1*d)/(2*(d+2-1)),6)) for d in (2,3,4,5)])
