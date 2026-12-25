# c-bar(lambda; k) = int_0^1 e(-k phi) P(edge | phi) dphi, P(edge|phi) = mean over (theta0, s) uniform
# of the h42 indicator: lines m = 0,1,...: W_m = 2 sqrt(2(m+phi)/lambda), d_m = ||theta0 + m s||;
# line non-empty iff d_m < W_m/2; two points iff 1 - d_m < W_m/2 (automatic if W_m >= 2).
# Edge iff the first non-empty line has two points.
import numpy as np, json, sys
rng = np.random.default_rng(1)
def pedge_given_phi(lam, phi, S=20000):
    th = rng.random(S); s = rng.random(S)
    decided = np.zeros(S, bool); edge = np.zeros(S, bool)
    for m in range(0, 200):
        W = 2*np.sqrt(2*(m+phi)/lam)
        d = np.abs(((th + m*s) + 0.5) % 1.0 - 0.5)
        nonempty = d < W/2
        two = (1 - d) < W/2
        new = nonempty & ~decided
        edge |= new & two
        decided |= new
        if decided.all() or W >= 2: 
            # once W>=2 every remaining undecided sample gets an edge at this line
            edge |= (~decided); break
    return edge.mean()
def cbar(lam, k, nphi=100, S=20000):
    phis = (np.arange(nphi)+0.5)/nphi
    P = np.array([pedge_given_phi(lam, p, S) for p in phis])
    return P, sum(P*np.exp(-2j*np.pi*k*phis))/nphi
out = {}
for lam in [0.5, 1.0, 2.0, 3.0, 5.0]:
    P, c1 = cbar(lam, 1); c2 = sum(P*np.exp(-2j*np.pi*2*((np.arange(100)+0.5)/100)))/100
    out[lam] = dict(P_edge=float(P.mean()), c1=[c1.real, c1.imag], abs_c1=abs(c1), abs_c2=abs(c2),
                    P_phi_min=float(P.min()), P_phi_max=float(P.max()))
    print(f"lambda={lam}: P_edge={P.mean():.4f} (1-l/4={1-lam/4:.4f}), P(edge|phi) in [{P.min():.3f},{P.max():.3f}], |cbar_1|={abs(c1):.4f}, |cbar_2|={abs(c2):.4f}")
json.dump(out, open('cbar.json','w'), indent=1)
