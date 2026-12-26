#!/usr/bin/env python3
"""gapH156 referee: (1) the weight produced by the double average of h154 Prop. 4 (tent in log gamma, not flat);
(2) own values of g(gamma) = gamma^(-1/3) rho(gamma), rho = int_0^1 min_{k>=1}(k^2 gamma + ||k beta||) dbeta,
flat log-average and tent-weighted average over [Gamma/8, 2Gamma] at Gamma = 1e-6; plain values at 1e-7, 1e-8."""
import numpy as np, json, time
I = 2.712521697793
cp = 2 ** (4 / 3) * I / np.pi ** 2

def rho(gamma, G):
    K0 = int(1.2 * gamma ** (-1 / 3)) + 2          # Lemma D: minimiser k <= 1.145 gamma^(-1/3)
    beta = (np.arange(G) + 0.5) / G
    m = np.full(G, np.inf)
    for k in range(1, K0 + 1):
        kb = k * beta
        np.minimum(m, k * k * gamma + np.abs(kb - np.rint(kb)), out=m)
    return float(m.mean())

out = {"c_prime": cp}
# (1) the weight: w(gamma) = (1/3) int_{max(1, gamma/Gamma)}^{min(2, 8 gamma/Gamma)} u^(1/3) du on [Gamma/8, 2Gamma]
def w(t):  # t = gamma/Gamma
    lo, hi = max(1.0, t), min(2.0, 8.0 * t)
    return 0.0 if hi <= lo else (hi ** (4 / 3) - lo ** (4 / 3)) / 4.0
ts = np.exp(np.linspace(np.log(1 / 8), np.log(2), 2001))
ws = np.array([w(t) for t in ts])
mass = np.trapezoid(ws, np.log(ts))
out["weight"] = {"mass": mass, "expected_mass_ln2_times_3/4(2^(4/3)-1)": np.log(2) * 0.75 * (2 ** (4 / 3) - 1),
                 "plateau": (2 ** (4 / 3) - 1) / 4, "w_at_ends": [ws[0], ws[-1]],
                 "w_at_quarter_and_one": [w(0.25), w(1.0)], "w_at_0.15_and_1.5": [w(0.15), w(1.5)]}
print("weight: mass %.6f (expected %.6f), plateau %.6f on [Gamma/4, Gamma], zero at the ends, w(0.15)=%.4f w(1.5)=%.4f"
      % (mass, out["weight"]["expected_mass_ln2_times_3/4(2^(4/3)-1)"], out["weight"]["plateau"], w(0.15), w(1.5)))

# (2) g on a log grid over [Gamma/8, 2Gamma], Gamma = 1e-6
t0 = time.time()
Gam = 1e-6
G = 400000
tg = np.exp(np.linspace(np.log(1 / 8), np.log(2), 33))
gv = np.array([rho(Gam * t, G) * (Gam * t) ** (-1 / 3) for t in tg])
flat = float(np.trapezoid(gv, np.log(tg)) / np.log(16))
wg = np.array([w(t) for t in tg])
tent = float(np.trapezoid(gv * wg, np.log(tg)) / np.trapezoid(wg, np.log(tg)))
out["averages_Gamma_1e-6"] = {"grid": G, "points": 33, "g_values": gv.tolist(), "flat_log_mean": flat,
                              "flat_minus_cprime": flat - cp, "tent_mean": tent, "tent_minus_cprime": tent - cp,
                              "g_min": float(gv.min()), "g_max": float(gv.max())}
print("Gamma=1e-6: flat log-mean %.7f (diff %+.1e), tent-weighted %.7f (diff %+.1e), g range [%.7f, %.7f]  t=%.0fs"
      % (flat, flat - cp, tent, tent - cp, gv.min(), gv.max(), time.time() - t0))
out["plain"] = []
for gamma, Gg in [(1e-7, 800000), (1e-8, 1600000)]:
    v = rho(gamma, Gg) * gamma ** (-1 / 3)
    out["plain"].append({"gamma": gamma, "grid": Gg, "g": v, "g_minus_cprime": v - cp})
    print("gamma=%.0e grid=%d: g = %.7f (diff %+.1e)  t=%.0fs" % (gamma, Gg, v, v - cp, time.time() - t0))
json.dump(out, open("/tmp/claude-1000/s/369893850648/scratchpad/gapH156/ref_weight.json", "w"), indent=1)
