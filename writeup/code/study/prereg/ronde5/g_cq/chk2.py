import math, sys
sys.path.insert(0, '.')
from ps import *
K = 160
def phi_local(q, d):
    u = float(q) ** (-d)
    den = (1 - u) ** 4
    return ((-4 * u * u + 4 * u ** 3 - u ** 4) / den, u * (2 - u) / den)
def x_local(q, d):
    Q = float(q) ** d
    return (0.0, (2 * Q - 3) / (Q - 2) ** 2)
Phi = polymul([32 / 81, 0, 112 / 81], series_exp(euler_log(2, phi_local, K, 3), K), K)
X = series_exp(euler_log(2, x_local, K, 2), K)
logC2 = 0.0
for d in range(2, 400):
    u = 2.0 ** (-d)
    logC2 += nirr(2, d) * math.log1p(-u * u / (1 - u) ** 2)
S0 = 4 * math.exp(logC2)
exact = {12: -270.9737, 16: -423.9597, 20: -607.7707, 23: -766.5358, 25: -882.3715, 27: -1006.2052}
for n in sorted(exact):
    m = n - 2
    print(n, exact[n], -32 * br(Phi, 2, m), -2 * S0 * S0 * br(X, 2, m))
def xi_local(q, d):
    u = float(q) ** (-d)
    den = (1 - u) ** 4
    c0 = (1 - u) * ((1 - 4 * u) + 2 * u * u) + u * (1 - 2 * u)
    c0m1 = (-4 * u * u + 4 * u ** 3 - u ** 4 + 2 * u * u * (1 - u)) / den
    return (c0m1, u * (2 - u) / den)
Xi = polymul([56 / 81, 0, 112 / 81], series_exp(euler_log(2, xi_local, K, 3), K), K)
print("corrected")
for n in sorted(exact):
    m = n - 2
    v = sum(Phi[0:m]) + sum(Xi[m + j] * 2.0 ** (-j) for j in range(0, 80))
    print(n, exact[n], -32 * v)
