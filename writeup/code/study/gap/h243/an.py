import json, sys
import numpy as np

rows = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "main.json"))
A = {}
for k in ("Y", "l", "minnorm", "M_first", "M_stable", "n_int", "censored"):
    A[k] = np.array([r[k] for r in rows], dtype=float)
M = A["M_stable"]
l = A["l"]
mn = A["minnorm"]

print(f"n = {len(M)}  censored = {int(A['censored'].sum())}  n_int>0 = {int((A['n_int']>0).sum())}")
print()
# C1: correlation of log M with log(1/minnorm), and kappa
lm, lx = np.log(M), np.log(1.0 / mn)
r = float(np.corrcoef(lm, lx)[0, 1])
kap = M * mn
print(f"C1  Pearson r(log M_stable, log 1/minnorm) = {r:.4f}   [registered >= 0.90]")
print(f"C1  kappa = median(M*minnorm) = {np.median(kap):.4f}   "
      f"quartiles {np.percentile(kap,25):.4f} / {np.percentile(kap,75):.4f}   [registered 0.3-1.0]")
sl = np.polyfit(lx, lm, 1)
print(f"    slope of log M on log(1/minnorm) = {sl[0]:.4f}  (1.0 = M proportional to 1/minnorm)")
print()
# also: how does minnorm relate to 1/l?
print(f"    median(l * minnorm) = {np.median(l*mn):.4f}  (equidistribution would give ~ 0.5/1)")
print()
# C2 / C3 per scale and per l-bin
for Y in sorted(set(A["Y"])):
    s = A["Y"] == Y
    print(f"C2  Y={Y:.0e}: median M/l = {np.median(M[s]/l[s]):.4f}   "
          f"median M = {np.median(M[s]):.0f}  max M = {M[s].max():.0f}  "
          f"max/median = {M[s].max()/np.median(M[s]):.2f}   [C2 registered 0.5-5.0, C4 >= 5]")
print()
qs = np.percentile(l, [0, 33, 67, 100])
print("C3  M/sqrt(l) by l-tercile:")
for i in range(3):
    s = (l >= qs[i]) & (l <= qs[i + 1])
    print(f"    l in [{qs[i]:.0f},{qs[i+1]:.0f}]  n={s.sum():>2}  median M/sqrt(l) = "
          f"{np.median(M[s]/np.sqrt(l[s])):.3f}   median M = {np.median(M[s]):.0f}")
a = np.median(M[(l >= qs[0]) & (l <= qs[1])] / np.sqrt(l[(l >= qs[0]) & (l <= qs[1])]))
b = np.median(M[(l >= qs[2]) & (l <= qs[3])] / np.sqrt(l[(l >= qs[2]) & (l <= qs[3])]))
print(f"    rise factor smallest -> largest tercile = {b/a:.2f}   [registered >= 1.5]")
print()
# global scaling exponents
for nm, x in (("l", l), ("1/minnorm", 1.0 / mn)):
    p = np.polyfit(np.log(x), lm, 1)
    print(f"    log M_stable ~ {p[0]:.3f} * log({nm}) + {p[1]:.2f}")
# joint: does minnorm explain M beyond l?
X = np.column_stack([np.log(l), np.log(1.0 / mn), np.ones(len(l))])
beta, *_ = np.linalg.lstsq(X, lm, rcond=None)
print(f"    joint: log M = {beta[0]:.3f} log l + {beta[1]:.3f} log(1/minnorm) + {beta[2]:.2f}")
res = lm - X @ beta
print(f"    joint R^2 = {1 - res.var()/lm.var():.4f}")
