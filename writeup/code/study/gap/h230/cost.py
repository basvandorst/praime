"""h230 P5: measured total cost (location assumed FREE), real numbers, fitted exponent.
cost = z + int_z^sqrt(Y) [ (1/ell) * (M + ell/M) ] dx ,  ell self-consistent with M = sqrt(ell)."""
import numpy as np, json
def ell_of(Y, x, d, iters=200):
    L = 1.0
    for _ in range(iters): L = (x**(d+2)/(max(L**0.5,1.0)*Y))**(1.0/(d+1))
    return L
def total_cost(Y, d, n=20000):
    # cut z where ell = 1 (below it pieces degenerate); direct cost z
    lo, hi = 2.0, Y**0.5
    for _ in range(200):
        mid = (lo*hi)**0.5
        if ell_of(Y, mid, d) < 1.0: lo = mid
        else: hi = mid
    z = hi
    xs = np.exp(np.linspace(np.log(z), np.log(Y**0.5), n))
    L = np.array([ell_of(Y, x, d) for x in xs])
    integrand = 2.0/np.sqrt(L)                      # (1/ell)*(2 sqrt(ell))
    pieces_cost = np.trapezoid(integrand, xs) if hasattr(np,'trapezoid') else np.trapz(integrand, xs)
    return z + pieces_cost, z
res = {}
print('P5: measured cost exponent, location free')
for d in (2, 3, 4):
    ks = [8, 10, 12, 14, 16]
    tot = []
    for k in ks:
        Y = 10.0**k; T, z = total_cost(Y, d)
        tot.append(T)
        print(f'  d={d} Y=1e{k}: total={T:.6e}  z=Y^{np.log(z)/np.log(Y):.4f}  '
              f'total/Y^pred={T/Y**((d+3)/(2*(2*d+3))):.4f}')
    sl = np.polyfit([k*np.log(10) for k in ks], np.log(tot), 1)[0]
    pred = (d+3)/(2*(2*d+3))
    res[d] = {'fitted': float(sl), 'closed': pred, 'diff': abs(sl-pred)}
    print(f'  => d={d}: fitted exponent={sl:.5f}  closed={pred:.5f}  |diff|={abs(sl-pred):.5f}\n')
json.dump(res, open('cost.json','w'), indent=1)
