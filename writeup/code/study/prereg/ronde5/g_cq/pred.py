import math, sys
sys.path.insert(0, '.')
from ps import *

def sigma(q, N=400):
    t = 0.0
    for k in range(2, N):
        if (k - 1) * math.log10(q) > 300:
            break
        t += totient(k) / (float(q) ** (k - 1) - 1.0)
    return t

def S0(q, D=600):
    s = 0.0
    for d in range(1, D):
        u = float(q) ** (-d)
        t = nirr(q, d) * math.log1p(-u * u / (1 - u) ** 2)
        s += t
        if abs(t) < 1e-30:
            break
    return math.exp(s)

def x_local(q, d):
    u = float(q) ** (-d)
    return (0.0, u * (2 - 3 * u) / (1 - 2 * u) ** 2)

def psid_local(q, d):
    u = float(q) ** (-d)
    den = (1 - u) ** 4
    return ((-u * u + 4 * u ** 3 - u ** 4) / den, u * (1 - 3 * u) / den)

def lambda1_direct(q, D=600):
    s = 0.0
    for d in range(1, D):
        Q = q ** d
        t = (nirr(q, d) * d * (2 * Q - 3) - 2 * (Q - 1) ** 2) / (Q - 1) ** 2
        s += t
        if d > 130:
            break
    return s

def c_of_q(q):
    return 1.5 + 1.0 / (q - 1) + sigma(q)

if __name__ == "__main__":
    print("q=2 check: Sigma_ronde4 = sigma(2)/2 =", repr(sigma(2) / 2), " c/kappa_inf =", repr(3 + 2.0 + 2 * sigma(2)), " 5+4Sigma =", repr(5 + 4 * (sigma(2) / 2)))
    print("q=2 c = 4*(3+2/(q-1)+2 sigma) =", repr(4 * (3 + 2 + 2 * sigma(2))), " 20+16Sigma =", repr(20 + 16 * sigma(2) / 2))
    for q in [3, 5, 7, 9, 11, 13, 25, 49, 101, 1001]:
        print("q=%5d sigma=%.15f Lambda1_direct=%.15f c=%.15f c/kinf=%.12f S0=%.15f" % (q, sigma(q), lambda1_direct(q) if q < 200 else float('nan'), c_of_q(q), 2 * c_of_q(q), S0(q) if q < 200 else float('nan')))
