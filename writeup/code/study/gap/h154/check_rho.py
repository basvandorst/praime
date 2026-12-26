#!/usr/bin/env python3
"""gapH154: numerical check of gamma^(-1/3) rho(gamma), rho(gamma) = int_0^1 min_{k>=1}(k^2 gamma + ||k beta||) d beta,
against c' = 2^(4/3) I / pi^2 with I = 2.712521697793 (vertex manuscript, Lemma 0),
and of the logarithmic average over [Gamma/8, 2 Gamma] used in the proof (Proposition 4).
Grid integration: m(beta) is piecewise linear with slopes +-k, |k| <= K0 = (3/2)^(1/3) gamma^(-1/3) (Lemma D),
so the midpoint rule on G cells has error <= K0/(2G) per cell in the worst case, i.e. total error <= K0/(2G)... we use
the mean of left and right Riemann sums whose difference bounds the error of the trapezoid value of a piecewise
linear function up to the finite number of kinks (<= P pieces, each kink costs <= K0/G^2): error <= P K0 / G^2."""
import numpy as np, json, sys, time
I = 2.712521697793
cp = 2**(4/3) * I / np.pi**2

def rho(gamma, G):
    K0 = int(1.2 * gamma**(-1/3)) + 2
    beta = (np.arange(G) + 0.5) / G
    m = np.full(G, np.inf)
    for k in range(1, K0 + 1):
        kb = k * beta
        d = np.abs(kb - np.rint(kb))
        np.minimum(m, k * k * gamma + d, out=m)
    return m.mean()

out = {"c_prime": cp, "I": I, "values": []}
t0 = time.time()
for gamma, G in [(1e-4, 400000), (1e-5, 400000), (1e-6, 400000), (1e-7, 400000), (1e-8, 200000)]:
    r = rho(gamma, G)
    v = r * gamma**(-1/3)
    out["values"].append({"gamma": gamma, "grid": G, "rho": r, "g": v, "g_minus_cprime": v - cp})
    print(f"gamma={gamma:.0e} grid={G} gamma^(-1/3) rho = {v:.7f}  (c' = {cp:.7f}, diff {v-cp:+.2e})  t={time.time()-t0:.0f}s")
# logarithmic average over [Gamma/8, 2 Gamma] with Gamma = 1e-6 (the range of gamma = Y/x^3 for x in [X,2X], Y in [Y0,2Y0])
Gam = 1e-6
gs = Gam * np.exp(np.linspace(np.log(1/8), np.log(2), 9))
vals = [rho(g, 200000) * g**(-1/3) for g in gs]
la = float(np.mean(vals))
out["log_average"] = {"Gamma": Gam, "gammas": gs.tolist(), "g_values": vals, "mean": la, "mean_minus_cprime": la - cp}
print(f"log-average of gamma^(-1/3) rho over [Gamma/8, 2Gamma], Gamma={Gam:.0e}: {la:.7f} (diff {la-cp:+.2e})")
json.dump(out, open(sys.argv[0].replace('.py', '.json'), 'w'), indent=1)
