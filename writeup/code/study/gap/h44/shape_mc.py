"""P_facet(mu) with the ACTUAL plane lattices v^perp cap Z^3 for primitive v with q0 <= |v|^2 <= q1
(v drawn uniformly from that set), versus the Haar model.  Translations random as in mc.py.
usage: shape_mc.py q0 q1 mu N [seed]
Also prints the mean normalised shortest vector of the actual shapes vs Haar sample.
"""
import sys, numpy as np
from math import gcd, isqrt
sys.path.insert(0, ".")
import mc

def plane_basis(v):
    """basis of {x in Z^3 : v.x = 0}, Gauss-reduced, returned as 2-d coordinates (covolume |v|)."""
    v = np.array(v, dtype=object)
    # integer kernel via extended gcd (Hermite): build 3x3 unimodular U with U v = (g,0,0)
    a, b, c = int(v[0]), int(v[1]), int(v[2])
    # kernel of a primitive v: g = gcd(a,b), u a + w b = g; k1 = (b/g, -a/g, 0), k2 = (u c, w c, -g)
    # (gcd(g, c) = 1 since v is primitive, so k1, k2 generate the whole kernel; covolume = |v|)
    def egcd(p, q):
        if q == 0:
            return (p, 1, 0)
        g, x, y = egcd(q, p % q)
        return (g, y, x - (p // q) * y)
    g1 = gcd(a, b)
    if g1 == 0:
        k1 = (1, 0, 0); k2 = (0, 1, 0)
    else:
        g, u, w = egcd(a, b)
        if g < 0:
            g, u, w = -g, -u, -w
        k1 = (b // g, -a // g, 0)
        k2 = (u * c, w * c, -g)
    assert a * k2[0] + b * k2[1] + c * k2[2] == 0 and a * k1[0] + b * k1[1] + c * k1[2] == 0
    K = np.array([k1, k2], dtype=float)
    # orthonormal frame in the plane
    n = np.array([a, b, c], float); n /= np.linalg.norm(n)
    e1 = K[0] / np.linalg.norm(K[0])
    e2 = np.cross(n, e1)
    B = np.array([[K[0] @ e1, K[0] @ e2], [K[1] @ e1, K[1] @ e2]])
    # Gauss reduction
    b1, b2 = B[0].copy(), B[1].copy()
    while True:
        if b1 @ b1 > b2 @ b2:
            b1, b2 = b2, b1
        ratio = (b1 @ b2) / (b1 @ b1)
        if abs(ratio) <= 0.5 + 1e-9:   # float-safe stop (ratio exactly 1/2 would otherwise oscillate)
            break
        m = round(ratio)
        b2 = b2 - m * b1
    det = abs(b1[0] * b2[1] - b1[1] * b2[0])
    s = 1 / np.sqrt(det)
    return b1 * s, b2 * s, det

def primitive_vectors(q0, q1):
    out = []
    m = isqrt(q1)
    for x in range(-m, m + 1):
        for y in range(-m, m + 1):
            s = x * x + y * y
            if s > q1:
                continue
            for z in range(-isqrt(q1 - s) if q1 - s >= 0 else 0, isqrt(q1 - s) + 1):
                q = s + z * z
                if q0 <= q <= q1 and gcd(gcd(abs(x), abs(y)), abs(z)) == 1:
                    out.append((x, y, z))
    return out

if __name__ == "__main__":
    q0, q1, mu, N = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    mc.rng = np.random.default_rng(seed)
    rng = mc.rng
    vs = primitive_vectors(q0, q1)
    shapes = [plane_basis(v) for v in vs]
    for (b1, b2, det), v in zip(shapes, vs):
        assert abs(det - np.sqrt(sum(c * c for c in v))) < 1e-6, (v, det)
    lam_actual = np.array([min(np.hypot(*b1), np.hypot(*b2)) for b1, b2, _ in shapes])
    haar = [mc.haar_lattice() for _ in range(20000)]
    lam_haar = np.array([min(np.hypot(*b1), np.hypot(*b2)) for b1, b2 in haar])
    print(f"q in [{q0},{q1}]: {len(vs)} primitive v; shortest vector (covolume 1): actual mean {lam_actual.mean():.4f}, "
          f"P(<0.8) {np.mean(lam_actual<0.8):.4f}; Haar mean {lam_haar.mean():.4f}, P(<0.8) {np.mean(lam_haar<0.8):.4f} (theory 3*0.64/pi = {3*0.64/np.pi:.4f})")
    ks = np.zeros(N, int)
    for i in range(N):
        b1, b2, _ = shapes[rng.integers(len(shapes))]
        tau0 = rng.uniform(0, 1, 2) @ np.array([b1, b2])
        sig = rng.uniform(0, 1, 2) @ np.array([b1, b2])
        phi = rng.uniform()
        j = 0
        while True:
            A = 2 * np.pi * (j + phi) * mu
            P = mc.points_in_disc(b1, b2, tau0 + j * sig, np.sqrt(A / np.pi))
            if len(P):
                ks[i] = mc.hull_vertex_count(P) if len(P) >= 3 else len(P)
                break
            j += 1
    Pf = np.mean(ks >= 3)
    print(f"mu={mu}: P_facet(actual shapes) = {Pf:.4f} +- {np.sqrt(Pf*(1-Pf)/N):.4f}")
