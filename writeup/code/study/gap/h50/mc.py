"""Monte Carlo for P_facet(mu) in the 3-d lattice-plane model (ball: circular sections).

Model: primitive normal v; lattice planes spaced 1/|v|; plane j at depth (j+phi)/|v|,
phi uniform in (0,1).  Each plane carries a translate of a fixed unimodular 2-d lattice L
(shape Haar on SL(2,Z) mod SL(2,R)), translation tau_j = tau_0 + j*sigma (tau_0, sigma uniform
on the torus).  In covolume-1 units the section of plane j is a disc of area A_j = 2*pi*(j+phi)*mu.
Facet iff the first non-empty plane holds >= 3 non-collinear points.  Also records the number
of hull vertices k of the point set in that plane (k = facet vertex count), and whether the
first non-empty plane has exactly 1 or 2 points.
"""
import numpy as np, sys, json, time

rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)

def haar_lattice():
    # fundamental domain |x|<1/2, x^2+y^2>1 with measure dx dy / y^2 ; rejection on x
    while True:
        x = rng.uniform(-0.5, 0.5)
        if rng.uniform() < np.sqrt(0.75) / np.sqrt(1 - x * x):
            break
    y0 = np.sqrt(1 - x * x)
    y = y0 / rng.uniform()
    s = 1 / np.sqrt(y)
    b1 = np.array([1.0, 0.0]) * s
    b2 = np.array([x, y]) * s
    return b1, b2

def points_in_disc(b1, b2, tau, R):
    # lattice points m*b1 + n*b2 + tau with |.| < R ; bounding box via dual basis
    # coordinates (m,n) of a point p: solve; range of m,n: |m| <= R*|b2|/|det| etc (det=1)
    nb1 = np.hypot(*b1); nb2 = np.hypot(*b2)
    # m ranges: m = (p - tau) x b2 / (b1 x b2): |m - m0| <= R*nb2
    M = np.array([[b1[0], b2[0]], [b1[1], b2[1]]])
    c = np.linalg.solve(M, -tau)  # coordinates of the disc centre (origin) in the lattice frame
    mm = np.arange(int(np.floor(c[0] - R * nb2)) - 1, int(np.ceil(c[0] + R * nb2)) + 2)
    nn = np.arange(int(np.floor(c[1] - R * nb1)) - 1, int(np.ceil(c[1] + R * nb1)) + 2)
    mg, ng = np.meshgrid(mm, nn, indexing="ij")
    px = mg * b1[0] + ng * b2[0] + tau[0]
    py = mg * b1[1] + ng * b2[1] + tau[1]
    mask = px * px + py * py < R * R
    return np.stack([px[mask], py[mask]], axis=1)

def hull_vertex_count(P):
    # 2-d convex hull vertex count (monotone chain); returns 1,2 for degenerate
    n = len(P)
    if n <= 2:
        return n
    idx = np.lexsort((P[:, 1], P[:, 0]))
    P = P[idx]
    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower = []
    for p in P:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 1e-12:
            lower.pop()
        lower.append(p)
    upper = []
    for p in P[::-1]:
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 1e-12:
            upper.pop()
        upper.append(p)
    k = len(lower) + len(upper) - 2
    if k < 3:
        return 2  # collinear
    return k

def sample(mu):
    b1, b2 = haar_lattice()
    tau0 = rng.uniform(0, 1, 2) @ np.array([b1, b2])
    sig = rng.uniform(0, 1, 2) @ np.array([b1, b2])
    phi = rng.uniform()
    j = 0
    while True:
        A = 2 * np.pi * (j + phi) * mu
        R = np.sqrt(A / np.pi)
        P = points_in_disc(b1, b2, tau0 + j * sig, R)
        if len(P) > 0:
            k = hull_vertex_count(P) if len(P) >= 3 else len(P)
            return len(P), k, j
        j += 1

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    mus = np.concatenate([np.geomspace(1e-3, 1e-1, 13)[:-1], np.geomspace(1e-1, 10, 25)[:-1], np.geomspace(10, 300, 10)])
    out = []
    t0 = time.time()
    for mu in mus:
        n = N if mu < 30 else max(2000, N // 10)
        npts = np.zeros(n, int); ks = np.zeros(n, int); js = np.zeros(n, int)
        for i in range(n):
            npts[i], ks[i], js[i] = sample(mu)
        facet = ks >= 3
        P = facet.mean()
        se = np.sqrt(P * (1 - P) / n)
        Ek = ks[facet].mean() if facet.any() else float("nan")
        out.append(dict(mu=float(mu), n=n, P_facet=float(P), se=float(se), P1=float((npts == 1).mean()),
                        P2=float(((npts >= 2) & ~facet).mean()), Ek=float(Ek), Ej=float(js.mean())))
        print(f"mu={mu:9.4f} n={n:6d} P_facet={P:.4f}+-{se:.4f} P1={out[-1]['P1']:.4f} P2={out[-1]['P2']:.4f} Ek={Ek:.3f} Ej={js.mean():.2f}  t={time.time()-t0:.0f}s", flush=True)
    json.dump(out, open(f"mc_{N}_{sys.argv[2] if len(sys.argv)>2 else 1}.json", "w"), indent=1)
