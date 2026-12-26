# rho(gamma) = E_beta' m(beta'), m = min_k (k^2 gamma + ||k beta'||); compare with c' gamma^(1/3), c' = 0.692543094.
import numpy as np, json, sys
out = []
for g in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
    K = int(1.2 * g**(-1/3)) + 2
    M = int(min(4e6, max(2e5, 40 * K**2)))
    kk = np.arange(1, K + 1)
    acc = 0.0
    for s in range(0, M, 20000):
        b = (np.arange(s, min(M, s + 20000)) + 0.5) / M
        v = np.full(len(b), np.inf)
        for k in kk:
            w = np.mod(k * b, 1.0); v = np.minimum(v, k * k * g + np.minimum(w, 1 - w))
        acc += v.sum()
    rho = acc / M
    out.append(dict(gamma=g, K=K, M=M, rho=rho, rho_over_g13=rho / g**(1/3)))
    print(json.dumps(out[-1]))
json.dump(out, open('rho_formula.json', 'w'))
