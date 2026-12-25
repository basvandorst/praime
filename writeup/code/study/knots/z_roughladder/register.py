# Writes the registered prediction for a cell from (i) the integer-level decomposition (decomp_{tag}_levels.json, no prime symbol),
# (ii) the HL pair model (hl_{XC}_c{cls}_{level}.json, geometry + prime counts only) and (iii) the generic ladder rule.
# argv: XC stride tag outfile
import json, sys, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, odd_squarefree
from sympy import primerange
XC = int(sys.argv[1]); stride = int(sys.argv[2]); tag = sys.argv[3]; outfile = sys.argv[4]
D = "/tmp/claude-1000/s/687288074341/scratchpad/z_roughladder/"
dl = json.load(open(D + f"decomp_{tag}_levels.json"))
LEV = [7, 31, 113, 499, "prime"]; names = ["a0.3", "a1.0", "a2.0", "L"]
top = int(4.2 * XC) + 20
PR = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
spf = spf_sieve(int(1.06 * XC) + 2)
ks = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)[::stride]
def Pwin(cls, name):
    kk = ks[ks % 4 == cls]
    if name == "L": x1 = np.zeros(len(kk), dtype=np.int64); x2 = 4 * kk
    else:
        a = float(name[1:]); x1 = np.ceil(kk * (1 - a / 2)).astype(np.int64); x2 = np.ceil(kk * (1 + a / 2)).astype(np.int64)
    return float(np.mean(np.searchsorted(PR, x2) - np.searchsorted(PR, x1)))
def F(q):
    a = q / (q * q - 1.0); b = 1.0 / (q + 1); n2 = (1 - 1.0 / q) ** 2
    g = (1 - 2 * a) / n2; sr = (1 - a) / n2; one = (1 - a - b) / (n2 * (1 - b)); both = 1 / n2
    return (1 - 1 / q) ** 2 * ((1 - 1 / q) * g + (1 / q) * sr) + 2 * (1 / q) * (1 - 1 / q) * one + (1 / q ** 2) * both
def ladder(z1, z2):
    v = 1.0
    for q in primerange(z1 + 1, (z2 if z2 != "prime" else 20000) + 1): v *= F(q)
    return v
G = ladder(7, "prime")
pred = {"XC": XC, "stride": stride, "ladder_7_to_prime": G, "ladder_7_to_z": {str(z): ladder(7, z) for z in LEV}, "cells": {}}
lines = []
for cls in (1, 3):
    for name in names:
        r = dl[f"{name}|{cls}"]; P = Pwin(cls, name); J = np.array(r["J"]); f = P / J ** 2
        oro7 = r["E_oro"][0] * f[0]; X7 = r["E_X"][0] * f[0]; Dro7 = r["E_Dro"][0] * f[0]; CR7 = np.sum(r["E_CR"][0]) * f[0]; CX7 = np.sum(r["E_CX"][0]) * f[0]
        oro_se7 = r["E_oro_se"][0] * f[0]; X_se7 = r["E_X_se"][0] * f[0]
        m = {z: json.load(open(D + f"hl_{XC}_c{cls}_{z}.json"))[name] for z in LEV}
        R7 = oro7 - Dro7 - CR7; XR7 = X7 - CX7
        c = dict(P=P, oro7=oro7, X7=X7, Dro7=Dro7, CR7=CR7, CX7=CX7, R7=R7, XR7=XR7, oro_se7=oro_se7, X_se7=X_se7,
                 mDro={str(z): m[z]["Dro"] for z in LEV}, mDsm={str(z): m[z]["Dsm"] for z in LEV},
                 mCR={str(z): sum(m[z]["CR"]) for z in LEV}, mCX={str(z): sum(m[z]["CX"]) for z in LEV})
        c["R_prime_pred"] = R7 * G; c["oro_prime_pred"] = m["prime"]["Dro"] + sum(m["prime"]["CR"]) + R7 * G
        c["X_prime_pred"] = sum(m["prime"]["CX"]) + XR7 * G
        pred["cells"][f"{name}|{cls}"] = c
        lines.append(f"class {cls} {name}: P={P:.0f}; level-7 inputs: own_ro={oro7:.4f} (se {oro_se7:.3f}) X={X7:.4f} (se {X_se7:.3f}) D_ro={Dro7:.4f} C_R={CR7:.4f} C_X={CX7:.4f} -> R7={R7:.4f} XR7={XR7:.4f}")
        lines.append("   model D_ro (7,31,113,499,prime): " + " ".join(f"{m[z]['Dro']:.4f}" for z in LEV) + " | D_sm: " + " ".join(f"{m[z]['Dsm']:.4f}" for z in LEV))
        lines.append("   model sum C_R: " + " ".join(f"{sum(m[z]['CR']):+.4f}" for z in LEV) + " | sum C_X: " + " ".join(f"{sum(m[z]['CX']):+.4f}" for z in LEV))
        lines.append(f"   PREDICTED primes: own_ro = {c['oro_prime_pred']:.4f}  (D {m['prime']['Dro']:.4f} + C {sum(m['prime']['CR']):+.4f} + R {R7 * G:+.4f});  X = {c['X_prime_pred']:.4f}  (C_X {sum(m['prime']['CX']):+.4f} + XR {XR7 * G:+.4f})")
json.dump(pred, open(D + f"pred_{tag}.json", "w"), indent=1)
open(D + outfile, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
