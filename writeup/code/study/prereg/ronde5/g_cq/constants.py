import sys, math
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from ps import *
from pred import S0, sigma, x_local, psid_local

def lam_x(q, D=140):
    l1 = Fr(0); l2 = Fr(0)
    for d in range(1, D):
        Q = q ** d
        w = Fr(2 * Q - 3, (Q - 1) ** 2)
        I = nirr(q, d)
        l1 += I * d * w - 2
        l2 += I * (d * (d - 1) * w - d * d * w * w) - 2 * (d - 1)
    return float(l1), float(l2)

def lam_d(q, D=140):
    l1 = Fr(0)
    for d in range(1, D):
        u = Fr(1, q ** d)
        I = nirr(q, d)
        l1 += I * d * u * (1 - 3 * u) / ((1 - u) * (1 - 2 * u)) - 1
    return float(l1)

def lam_d_closed(q, N=300):
    s = 0.0
    for k in range(2, N):
        if (k - 1) * math.log10(q) > 300:
            break
        s += k * nirr(2, k) / 2.0 / (float(q) ** (k - 1) - 1)
    return -s

def consts(q):
    L1, L2 = lam_x(q)
    s0 = S0(q)
    B = 1.5 + 1.0 / (q - 1) - L1
    C = 1 - L1 + (L2 + L1 * L1) / 2 + (1 - L1) / (q - 1) + q / (q - 1) ** 2
    LD = lam_d(q)
    CD = s0 * (1 + 1.0 / (q - 1) - LD)
    return dict(L1=L1, L2=L2, S0=s0, B=B, C=C, LD=LD, LDc=lam_d_closed(q), CD=CD, sigma=sigma(q))

if __name__ == "__main__":
    q = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    c = consts(q)
    for k, v in c.items():
        print("%-6s %.15f" % (k, v))
    print("c(q) = B =", repr(c['B']), " closed 3/2+1/(q-1)+sigma =", repr(1.5 + 1.0 / (q - 1) + c['sigma']))
    d2 = -(c['C'] + 2 * c['CD'])
    print("d2_div = -(C + 2 C_D) =", repr(d2))
    K = 200
    X = euler_series(q, x_local, K)
    PD = euler_series(q, psid_local, K)
    s0 = c['S0']
    print("check expansions of Br at large n:")
    for n in [20, 40, 80]:
        bx = s0 * s0 * br(X, q, n)
        bd = br(PD, q, n)
        print("  n=%d  S0^2 Br[X] - (n^2/2 + B n + C) = %.3e   Br[PsiD] - (S0 n + C_D) = %.3e" % (n, bx - (n * n / 2 + c['B'] * n + c['C']), bd - (s0 * n + c['CD'])))
    print()
    print(" n   I(n)            kappa_2term       kappa_div(expansion)   kappa_HLdiv(exact finite n, no SE term)")
    for n in range(6, 19):
        I = nirr(q, n)
        qn = float(q) ** n
        nadm = qn - 1
        t1 = qn * (1 - 1.0 / I) / nadm
        t2 = 2 * I * qn * s0 / (qn * nadm)
        F = -s0 * s0 * br(X, q, n) - 2 * br(PD, q, n)
        t3 = I * I / (qn * nadm) * F
        k2 = 0.5 - c['B'] / n
        kd = 0.5 - c['B'] / n + d2 / n ** 2
        print("%2d %12d  %.6f   %.6f   %.6f" % (n, I, k2, kd, t1 + t2 + t3))
