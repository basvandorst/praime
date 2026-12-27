"""Is P1's residual my truncation? Convergence in M at the worst case."""
import math
beta = 0.68498925; n = 200
def var_parseval(beta, n, M):
    s = 0.0
    for m in range(1, M + 1):
        sb = math.sin(math.pi * m * beta)
        term = float(n*n) if abs(sb) < 1e-14 else (math.sin(math.pi*m*n*beta)/sb)**2
        s += term/(m*m)
    return (6.0/math.pi**2)*s
def var_statform(beta, n):
    s = float(n)
    for d in range(1, n):
        u = (d*beta) % 1.0
        s += 12.0*(n-d)*(u*u - u + 1.0/6.0)
    return s
vs = var_statform(beta, n)
print(f"statform (exact identity)            = {vs:.9f}")
for M in (2*10**5, 10**6, 5*10**6, 2*10**7):
    vp = var_parseval(beta, n, M)
    print(f"Parseval M = {M:>10}  -> {vp:.9f}   relerr {abs(vp-vs)/vs:.3e}")
