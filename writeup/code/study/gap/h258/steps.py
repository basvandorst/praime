"""P5: least bandwidth T that resolves an N-step staircase to within 1/4 of a jump,
at every point at distance >= Delta from a step. Exact minimax by linear programming."""
import json, sys
import numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(1227)

def minimax(N, T, rho=0.25, nsamp=3000, seed=0):
    """Best sup-norm error of  alpha*u + bandwidth-T Fourier  against the staircase,
    measured only at points >= rho*(mean spacing) from any step."""
    r = np.random.default_rng(seed)
    steps = np.sort(r.uniform(0, 2 * np.pi, N))
    sp = 2 * np.pi / N
    Delta = rho * sp
    u = np.linspace(0, 2 * np.pi, nsamp)
    ok = np.min(np.abs(u[:, None] - steps[None, :]), axis=1) >= Delta
    u = u[ok]
    S = np.searchsorted(steps, u).astype(float)          # staircase, unit jumps
    cols = [u, np.ones_like(u)]
    for k in range(1, T + 1):
        cols += [np.cos(k * u), np.sin(k * u)]
    M = np.column_stack(cols)
    n = M.shape[1]
    # min t  s.t.  M x - S <= t,  -(M x - S) <= t
    A = np.vstack([np.hstack([M, -np.ones((len(u), 1))]),
                   np.hstack([-M, -np.ones((len(u), 1))])])
    b = np.concatenate([S, -S])
    c = np.zeros(n + 1); c[-1] = 1.0
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * n + [(0, None)],
                  method="highs")
    return res.fun if res.success else np.inf

def least_T(N, tol=0.25, Tmax=200, seed=0):
    lo, hi = 1, Tmax
    if minimax(N, Tmax, seed=seed) >= tol:
        return None, minimax(N, Tmax, seed=seed)
    while lo < hi:                                        # bisection on T
        mid = (lo + hi) // 2
        if minimax(N, mid, seed=seed) < tol:
            hi = mid
        else:
            lo = mid + 1
    return lo, minimax(N, lo, seed=seed)

if __name__ == "__main__":
    out = []
    for N in [int(a) for a in sys.argv[1:]]:
        T, err = least_T(N)
        out.append(dict(N=N, least_T=T, err_at_least_T=round(float(err), 5),
                        ratio=round(T / N, 4) if T else None))
        print("N=%3d  least bandwidth T=%s  (minimax err there %.4f)   T/N=%s"
              % (N, T, err, round(T / N, 3) if T else "n/a"))
    json.dump(out, open("steps_%s.json" % "_".join(sys.argv[1:]), "w"), indent=1)
