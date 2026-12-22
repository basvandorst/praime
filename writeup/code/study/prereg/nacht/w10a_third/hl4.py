"""hl4.py: pooled excess cumulants eps_r = (kappa_r - kappa_r^bin)/kappa_1 (r = 2, 3, 4) per j = n - D from hl4.c
output files, with the binomial of the pooled mean and variance ratio as in bins.py (its last columns), plus the
M2 deficit and the M3/M4 closures.  Usage: python3 hl4.py label=file [label=file ...]
A '+' joins seeds: label=f1+f2 pools the files (sums of the moment tables)."""
import sys, numpy as np

def bincum(n, p):
    q = 1 - p; return np.array([n*p, n*p*q, n*p*q*(1-2*p), n*p*q*(1-6*p*q)])

def load(paths):
    tabs = None
    for p in paths:
        r = np.loadtxt(p)
        if tabs is None: tabs = r
        else:
            # align on (k, bin)
            d = {(int(a[0]), int(a[1])): a.copy() for a in tabs}
            for a in r:
                key = (int(a[0]), int(a[1]))
                if key in d: d[key][2:] += a[2:]
                else: d[key] = a.copy()
            tabs = np.array(list(d.values()))
    return tabs

def eps_table(rows):
    D = int(rows[:, 0].min()); out = {}
    for k in sorted(set(rows[:, 0].astype(int))):
        R = rows[rows[:, 0] == k]; N = R[:, 2].sum()
        W = np.zeros(4)
        for r in R:
            n, S1, S2, S3, S4 = r[2:7]; mu = S1 / n; a2, a3, a4 = S2 / n, S3 / n, S4 / n
            m2 = a2 - mu**2; m3 = a3 - 3*mu*a2 + 2*mu**3; m4 = a4 - 4*mu*a3 + 6*mu**2*a2 - 3*mu**4
            W += n * np.array([mu, m2, m3, m4 - 3*m2**2])
        k1, k2, k3, k4 = W / N; rho = k2 / k1
        b = bincum(k1 / (1 - rho), 1 - rho)
        out[k - D] = (N, k1, rho, (k3 - b[2]) / k1, (k4 - b[3]) / k1)
    return D, out

if __name__ == "__main__":
    res = {}
    for arg in sys.argv[1:]:
        label, files = arg.split("=", 1); rows = load(files.split("+")); D, t = eps_table(rows); res[label] = (D, t)
    js = sorted(set(j for D, t in res.values() for j in t))
    print("label            " + "".join(f"| j={j}: k1    rho    eps3    eps4   " for j in js))
    for label, (D, t) in res.items():
        line = f"{label:16s} "
        for j in js:
            if j in t: N, k1, rho, e3, e4 = t[j]; line += f"| {k1:6.3f} {rho:.3f} {e3:+.4f} {e4:+.4f} "
            else: line += "| " + " " * 29
        print(line)
