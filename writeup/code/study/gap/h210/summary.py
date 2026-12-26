"""h210: pooled estimates, the candidate's value, and the circularity of mu/(sqrt2 sigma)."""
import json, math, glob
import numpy as np
CP, K0C, LN2 = 0.692543, 1.1447, math.log(2)
cand = CP * LN2 / (2 * K0C ** 2)
print("candidate c' ln2 / (2 * 1.1447^2) = %.7f" % cand)
print("as written with K_0 = 1.1447 Y^eta at Y=1e8, eta=0.129: c' ln2/(2 K_0^2) = %.3e  (vanishes like Y^(-2eta))"
      % (CP * LN2 / (2 * (K0C * 1e8 ** 0.129) ** 2)))
pool = []
for f in ["r_s1.json", "r_s2.json", "r_top_small.json", "r_pool_21.json", "r_pool_22.json", "r_pool_23.json"]:
    for r in json.load(open(f))["rows"]:
        if r["Y0"] == 100000000 and r["X"] == 5000:
            pool.append((r["v"], r["v_se"]))
v = np.array([p[0] for p in pool]); se = np.array([p[1] for p in pool])
w = 1 / se ** 2
vbar = float((v * w).sum() / w.sum()); sebar = float(1 / math.sqrt(w.sum()))
spread = float(v.std(ddof=1) / math.sqrt(len(v)))
print("\n1e8 top octave, %d independent seeds: v = %.4f +- %.4f (inverse-variance) ; seed-spread SE %.4f"
      % (len(v), vbar, sebar, spread))
print("  values:", np.round(v, 4))
print("  candidate is %.1f sigma away (using the larger error bar %.4f)" % (abs(vbar - cand) / max(sebar, spread), max(sebar, spread)))
for f, lab in [("r_top_1e9.json", "1e9 top"), ("r_top_1e10.json", "1e10 top")]:
    r = json.load(open(f))["rows"][0]
    print("  %-9s v = %.4f +- %.4f  -> candidate %.1f sigma away" % (lab, r["v"], r["v_se"], abs(r["v"] - cand) / r["v_se"]))
print("\nfixed eta = 0.1165 family:")
for f in ["r_fixeta_a.json", "r_fixeta_b.json"]:
    for r in json.load(open(f))["rows"]:
        print("  Y=%.0e X=%6d K0_bot=%5.1f  v=%.4f +- %.4f" % (r["Y0"], r["X"], r["K0_bot"], r["v"], r["v_se"]))
print("\nblock-length dependence (Y=1e8, from X=5000):")
for r in json.load(open("blocklen.json"))["rows"][:3]:
    diag = 0.9525 * r["V_mean"]
    print("  (X,%5d] ln-ratio %.4f  v=%.4f  diag~%.1f  offdiag=%.1f  offdiag/mu=%.3f"
          % (r["hi"], r["ln_ratio"], r["v"], diag, r["var"] - diag, (r["var"] - diag) / r["V_mean"]))
c = json.load(open("cov_1e8_5000.json"))
print("\ndecomposition at 1e8 octave: mu=%.2f var=%.2f diag=%.2f (v_diag=%.4f) offdiag=%.2f (=%.3f mu)"
      % (c["V_mean"], c["var_V"], c["diagonal"], c["v_diag"], c["offdiag_total"], c["offdiag_total"] / c["V_mean"]))
mu = CP * LN2 * 1e8 ** (1 / 3.0)
print("\ncircularity: mu/(sqrt2 sigma) = sqrt(mu/(2v)) identically.")
for lab, vv in [("251's v=0.1817", 0.1817), ("true v=%.4f" % vbar, vbar), ("candidate", cand)]:
    r = math.sqrt(mu / (2 * vv))
    print("  %-16s -> mu/(sqrt2 sigma) = %6.2f = %.4f Y^(1/6)   (K_0 top of band = %.4f Y^(1/6))"
          % (lab, r, r / 1e8 ** (1 / 6.0), K0C))
