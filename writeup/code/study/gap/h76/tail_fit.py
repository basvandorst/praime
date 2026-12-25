"""P_edge(lambda) at large lambda with the exact evaluator; fit lam^2 P = 8/3 + c3/lam + c4/lam^2 + ..."""
import numpy as np, json, sys
from integrate import pedge
nphi = int(sys.argv[1]) if len(sys.argv) > 1 else 32
lams = [3, 5, 10, 100, 200, 300, 500, 800, 1000, 1500, 2000, 3000, 4000, 6000, 8000]
rows = []
for lam in lams:
    P = pedge(float(lam), nphi); P2 = pedge(float(lam), 2 * nphi)
    rows.append((lam, P, P2)); print(lam, f"{P:.12e}", f"{P2:.12e}", f"lam^2 P - 8/3 = {lam*lam*P - 8/3:.6e}", f"x lam = {(lam*lam*P-8/3)*lam:.6f}", flush=True)
json.dump(rows, open("tail_rows.json", "w"), indent=1)
big = [(l, P) for l, P, _ in rows if l >= 500]
L = np.array([b[0] for b in big], float); y = np.array([b[1] for b in big]) * L ** 2 - 8 / 3
# fit y = c3/L + c4/L^2 + c5/L^3
A = np.vstack([1 / L, 1 / L ** 2, 1 / L ** 3]).T
c, *_ = np.linalg.lstsq(A, y, rcond=None)
print("fit c3,c4,c5 =", c, "resid", y - A @ c)
A2 = np.vstack([1 / L, 1 / L ** 2]).T
c2, *_ = np.linalg.lstsq(A2, y, rcond=None)
print("fit c3,c4 =", c2, "resid", y - A2 @ c2)
json.dump(dict(c345=c.tolist(), c34=c2.tolist()), open("tail_fit.json", "w"))
