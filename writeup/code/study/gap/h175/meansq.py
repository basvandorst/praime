# h175: T' = sum_{1<=|r|<=N, |R|<=N'} |S(r,R)|^2 via the pair sum
#   T' = sum_{x,x'} (D_N(phi1) - 1) D_N'(phi2),  phi1 = Y/x - Y/x',  phi2 = Y/x^2 - Y/x'^2,
# split by j = x' - x into the four regimes of PROOF.md.  Usage: meansq.py Y exponent eps
# Not run by the fork (shell refused); predictions P1-P4 of PROOF.md are registered against it.
import numpy as np, sys, json, math, time
Y = float(sys.argv[1]); e = float(sys.argv[2]); eps = float(sys.argv[3])
X = int(Y**e); gamma = Y/X**3; K0 = 1.1447*gamma**(-1/3); rho = 0.6925*gamma**(1/3)
N = int(round(1/(eps*rho))); Np = int(round(1.5*K0*N)); m = 1/(2*gamma*Np); J = 1/(2*gamma)
Bp = 2*N*(2*Np + 1)                      # box without the r = 0 line
def dirich(t, N):
    t = np.mod(t, 1.0); s = np.sin(np.pi*t); num = np.sin((2*N + 1)*np.pi*t)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(np.abs(s) < 1e-13, 2*N + 1.0, num/s)
xs = np.arange(X + 1, 2*X + 1, dtype=np.float64)
reg = {'j<=m': 0.0, 'm<j<J/2': 0.0, 'J/2<=j<J': 0.0, 'j>=J': 0.0}
t0 = time.time()
for j in range(1, X):
    x = xs[:X - j]; xp = x + j
    phi1 = Y/x - Y/xp; phi2 = Y/x**2 - Y/xp**2
    v = float(np.sum((dirich(phi1, N) - 1.0)*dirich(phi2, Np)))
    if j <= m: reg['j<=m'] += 2*v
    elif j < J/2: reg['m<j<J/2'] += 2*v
    elif j < J: reg['J/2<=j<J'] += 2*v
    else: reg['j>=J'] += 2*v
diag = X*Bp
tot = diag + sum(reg.values())
out = dict(Y=Y, X=X, eps=eps, N=N, Np=Np, Bp=Bp, m=m, J=J, K0=K0, diag=diag,
           regimes_rel={k: v/diag for k, v in reg.items()}, total_rel=tot/diag, secs=time.time() - t0)
print(json.dumps(out))
with open('/tmp/claude-1000/s/369893850648/scratchpad/gapH175/meansq.jsonl', 'a') as f:
    f.write(json.dumps(out) + '\n')
