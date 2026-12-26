# Referee h139 item 5: rho(gamma) = int_0^1 min_{k>=1}(k^2 gamma + ||k beta||) dbeta, gamma^(-1/3) rho vs c' = 0.692543094.
# Midpoint rule with two grid sizes (N, 2N) to show convergence; K = 1.2 gamma^(-1/3) + 2 suffices (Lemma D: minimiser <= 1.145 gamma^(-1/3)).
import numpy as np, json, sys, time
g = float(sys.argv[1]); N = int(float(sys.argv[2]))
K = int(1.2 * g ** (-1 / 3)) + 2
kk = np.arange(1, K + 1)
def rho(N):
    acc = 0.0; chunk = 400000
    for s in range(0, N, chunk):
        b = (np.arange(s, min(N, s + chunk)) + 0.5) / N
        v = np.full(len(b), np.inf)
        for k in kk:
            w = np.mod(k * b, 1.0); v = np.minimum(v, k * k * g + np.minimum(w, 1 - w))
        acc += v.sum()
    return acc / N
t0 = time.time(); r1 = rho(N); r2 = rho(2 * N)
res = dict(gamma=g, K=K, N=N, rho_N=r1, rho_2N=r2, ratio_N=r1 / g ** (1 / 3), ratio_2N=r2 / g ** (1 / 3),
           cprime=0.692543094, diff_2N=r2 / g ** (1 / 3) - 0.692543094, seconds=time.time() - t0)
print(json.dumps(res)); json.dump(res, open(f'ref_rho_{g:g}.json', 'w'))
