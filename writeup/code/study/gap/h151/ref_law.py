# gapH151: T^2 ell^2 law versus T^2 ell x plateau from the five measured Var V/(T^2 ell^2) values of section 176, ell = 0.09 ln Y.
import math, numpy as np
Ys = np.array([1e8, 1e9, 1e10, 1e11, 1e12]); v = np.array([0.0958, 0.0955, 0.0953, 0.0974, 0.1029])   # Var V/(T^2 ell^2)
ell = 0.09 * np.log(Ys); vl = v * ell                                                                  # Var V/(T^2 ell)
print("Var V/(T^2 ell^2):", v, " spread", f"{v.max()/v.min()-1:.3f}")
print("Var V/(T^2 ell):  ", np.round(vl, 4), " spread", f"{vl.max()/vl.min()-1:.3f}")
a = np.polyfit(np.log(ell), np.log(v * ell * ell), 1); print(f"fit Var V/T^2 = c ell^a: a = {a[0]:.3f}")
model = np.array([0.1073, 0.1110, 0.1165, 0.1219, 0.1277]); print("model R/(T^2 ell^2):", model, " ratio V/model", np.round(v / model, 3))
b = np.polyfit(np.log(ell), np.log(model * ell * ell), 1); print(f"model fit exponent in ell: {b[0]:.3f}")
