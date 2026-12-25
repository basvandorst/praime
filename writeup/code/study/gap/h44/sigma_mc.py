"""Experiment A: actual plane-lattice shape AND actual inter-plane translation sigma (projection of w
with v.w = 1, a torsion point of order |v|^2 in the torus), random tau_0 and phi.
usage: sigma_mc.py q0 q1 mu N"""
import sys, numpy as np
from math import gcd
sys.path.insert(0, ".")
import mc, shape_mc as S

def egcd(p, q):
    if q == 0: return (p, 1, 0)
    g, x, y = egcd(q, p % q); return (g, y, x - (p // q) * y)

def basis_and_sigma(v):
    a, b, c = v
    g, u, w = egcd(a, b)
    if g < 0: g, u, w = -g, -u, -w
    if g == 0:
        k1, k2, wv = (1, 0, 0), (0, 1, 0), (0, 0, c)   # c = +-1
    else:
        k1 = (b // g, -a // g, 0); k2 = (u * c, w * c, -g)
        g2, s, t = egcd(g, c)
        if g2 < 0: g2, s, t = -g2, -s, -t
        assert g2 == 1
        wv = (s * u, s * w, t)
    assert a * wv[0] + b * wv[1] + c * wv[2] == 1
    n = np.array(v, float); n /= np.linalg.norm(n)
    K = np.array([k1, k2], float)
    e1 = K[0] / np.linalg.norm(K[0]); e2 = np.cross(n, e1)
    B = np.array([[K[0] @ e1, K[0] @ e2], [K[1] @ e1, K[1] @ e2]])
    sig = np.array([np.array(wv, float) @ e1, np.array(wv, float) @ e2])
    b1, b2 = B[0].copy(), B[1].copy()
    while True:
        if b1 @ b1 > b2 @ b2: b1, b2 = b2, b1
        ratio = (b1 @ b2) / (b1 @ b1)
        if abs(ratio) <= 0.5 + 1e-9: break
        b2 = b2 - round(ratio) * b1
    det = abs(b1[0] * b2[1] - b1[1] * b2[0]); sc = 1 / np.sqrt(det)
    return b1 * sc, b2 * sc, sig * sc

q0, q1, mu, N = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(5); mc.rng = rng
vs = S.primitive_vectors(q0, q1)
data = [basis_and_sigma(v) for v in vs]
ks = np.zeros(N, int)
for i in range(N):
    b1, b2, sig = data[rng.integers(len(data))]
    tau0 = rng.uniform(0, 1, 2) @ np.array([b1, b2]); phi = rng.uniform(); j = 0
    while True:
        A = 2 * np.pi * (j + phi) * mu
        P = mc.points_in_disc(b1, b2, tau0 + j * sig, np.sqrt(A / np.pi))
        if len(P):
            ks[i] = mc.hull_vertex_count(P) if len(P) >= 3 else len(P); break
        j += 1
Pf = np.mean(ks >= 3)
print(f"q in [{q0},{q1}], mu={mu}: P_facet(actual shape + actual sigma) = {Pf:.4f} +- {np.sqrt(Pf*(1-Pf)/N):.4f}")
