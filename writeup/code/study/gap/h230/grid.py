"""h230: independent numerical optimiser. No closed form used; exponent space, brute grid."""
import numpy as np, json
def total_exponent(d, c, nth=200001, nmu=4001, zeta_grid=None):
    # per scale theta: choose mu >= 1-c (so the output size ell^(1-mu) <= ell^c) minimising the block cost
    th = np.linspace(1e-9, 0.5, nth)
    mus = np.linspace(1-c, 6.0, nmu)
    best_per_theta = np.full(nth, -np.inf)
    for mu in mus:
        lam = (th*(d+2) - 1.0)/(d+1.0+mu)
        lam = np.where(lam > 0, lam, 0.0)            # pieces shorter than 1 integer are not used
        # block cost exponent = (#pieces) + per-piece cost;  per-piece = max(M, output) = ell^max(mu,1-mu)
        per = np.maximum(mu, 1.0-mu)*lam
        blk = (th - lam) + per
        blk = np.where(lam > 0, blk, th)             # degenerate scales: direct evaluation
        best_per_theta = np.maximum(best_per_theta, -np.inf)
        best_per_theta = np.where(np.isinf(best_per_theta), blk, np.minimum(best_per_theta, blk)) \
            if mu == mus[0] else np.minimum(best_per_theta, blk)
    out = {}
    for zeta in (zeta_grid if zeta_grid is not None else np.linspace(0.0, 0.5, 501)):
        mask = th >= zeta
        tot = max(zeta, float(best_per_theta[mask].max()) if mask.any() else 0.0)
        out[float(zeta)] = tot
    zbest = min(out, key=lambda k: out[k])
    return out[zbest], zbest, th[int(np.argmax(np.where(th >= zbest, best_per_theta, -np.inf)))]
res = {}
for d in range(1, 9):
    c = 0.5
    tot, zbest, th_arg = total_exponent(d, c)
    closed = (2 - c + c*d)/(2*(d + 2 - c))
    res[d] = {'grid': tot, 'closed': closed, 'abs_err': abs(tot-closed), 'z_opt': zbest, 'theta_argmax': float(th_arg)}
    print(f"d={d}: grid={tot:.10f} closed={closed:.10f} |err|={abs(tot-closed):.3e} "
          f"z_opt=Y^{zbest:.3f} argmax theta={th_arg:.4f}")
# c-sweep at d=3,4 to locate the tie with 1/3
print()
for d in (2, 3, 4, 5):
    for c in (0.40, 0.45, 0.50, 0.5455, 0.55, 0.60):
        tot, zbest, _ = total_exponent(d, c, nth=20001, nmu=801)
        closed = (2 - c + c*d)/(2*(d + 2 - c))
        flag = 'BEATS 1/3' if tot < 1/3 - 1e-9 else ('ties' if abs(tot-1/3) < 1e-9 else '')
        print(f"d={d} c={c:.4f}: grid={tot:.8f} closed={closed:.8f} |err|={abs(tot-closed):.2e} {flag}")
json.dump(res, open('grid.json','w'), indent=1)
