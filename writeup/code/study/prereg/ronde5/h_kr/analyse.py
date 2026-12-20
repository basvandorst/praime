import re
from fractions import Fraction
from decimal import Decimal, getcontext
from predict import W, WP, G, x, D
from consts import irr, S0, M

getcontext().prec = 40


def val(fn, key):
    for line in open(fn):
        if key in line:
            return line
    return None


print("H3: S0 sum_d w_d [sum_r N_r^2 - I] (twin-route B) against the S-array engine sum_h S A")
print("n  D-route sumSA  S-route(kr) sumSA  rel diff  kappa6s rel diff  direct==twin per modulus")
for n in range(14, 28):
    d = Decimal(val("krv_%d.txt" % n, "DROUTE sumSA").split()[-1])
    s = Decimal(re.search(r"sumSA=(\S+)", val("krs_%d.txt" % n, "SROUTE n=%d sumS=" % n)).group(1))
    k6 = None
    try:
        k6 = Decimal(re.search(r"sumSA=(\S+)", val("k6s_%d.txt" % n, "KSR")).group(1))
    except Exception:
        pass
    dirok = "-"
    try:
        a = val("krv_%d.txt" % n, "checksum").split()
        b = val("dir_%d.txt" % n, "checksum").split()
        dirok = "yes" if a[3] == b[6] and a[5] == b[8] else "NO"
    except Exception:
        pass
    print(n, "%.16e" % d, "%.16e" % s, "%.2e" % abs(d / s - 1), "%.2e" % abs(d / k6 - 1) if k6 else "-", dirok)

print()
print("H1: kappa_sr, D-route (float128, no S array) vs S-route (double S array), and diagonal prediction")
ks = {}
for n in range(14, 28):
    kd = float(val("krv_%d.txt" % n, "DROUTE kappa_sr").split()[-1])
    kss = float(val("krs_%d.txt" % n, "exact sumS2").split()[-1])
    ks[n] = kd
    m = n - 2; K = m - 1; I = irr(n); q = 2 ** n
    sW = sum(W[:K + 1]); sWP = sum(WP[:K + 1]); sG = sum(G[:K + 1])
    Xr = sWP - sW / I + Fraction(q, n * n * I * I) * sG
    Ysum = sum(x[k] * (2 ** (m - k) - 1) for k in range(0, m))
    kdiag = float(q * (D(Xr) * q / (S0 * D(Ysum)) - 1))
    print(n, "%.10f" % kd, "%.10f" % kss, "%.1e" % (kd - kss), "diag %.6f" % kdiag, "meas-diag %+.4f" % (kd - kdiag))

print()
print("H4: aggregate rho = sum_d w_d V(d) / sum_d w_d Vdiag(d)")
for n in range(14, 28):
    rows = [l.split() for l in open("krv_%d.txt" % n) if l.startswith("PERDEG ") and l.split()[1].isdigit()]
    sV = sum(Decimal(r[5]) for r in rows)
    sVd = sum(Decimal(r[6]) for r in rows)
    K = n - 3
    pred = Decimal(2) ** n / (n * n) * D(sum(G[:K + 1]))
    I = irr(n); base = Decimal(I * I) / Decimal(2) ** n
    print(n, "sum wV = %.8e" % sV, "sum wVdiag = %.8e (predict.py %.8e)" % (sVd, pred), "rho = %.6f" % (sV / sVd), "rho-1 = %+.5f" % (sV / sVd - 1),
          "(S0/M)(sum wV - sum wVd)/base = %+.4f" % (S0 / M * (sV - sVd) / base))
