# USp(2N) prediction (finite N, exact unfolding with the mean zero density) of the one-level and
# two-point connected parts of Var(S_m) for the near-field construction of knots/z_nearfield
# (Gaussian window sigma in log p around Pbar; two L-functions per modulus: conductors |D| and 4|D|).
# Determinantal kernel of USp(2N) eigenangles in (0, pi): K(x, y) = (2/pi) sum_{j=1}^N sin(jx) sin(jy).
# Zero gamma <-> angle theta via Nbar(gamma) = N theta / pi, Nbar(gamma) = int_0^gamma rho, rho = (1/2pi)[log(q/pi) + Re psi(1/4 + a/2 + i t/2)].
import numpy as np, math, sys
from scipy.special import digamma
from scipy.integrate import cumulative_trapezoid
Pbar = float(sys.argv[1]) if len(sys.argv) > 1 else 11623.0
N = int(sys.argv[2]) if len(sys.argv) > 2 else 80
sig = 0.25; L0 = math.log(Pbar)
def G(x): return np.exp(-(x - L0)**2/(2*sig**2)) * np.exp(x/2) / x
xs = np.linspace(L0 - 8*sig, L0 + 8*sig, 4001); dx = xs[1]-xs[0]; Gx = G(xs)
def h(t):
    t = np.atleast_1d(t); out = np.empty(len(t))
    for i in range(0, len(t), 500): out[i:i+500] = (Gx[None,:] * np.cos(np.outer(t[i:i+500], xs))).sum(1) * dx
    return out
gmax = 26.0; ng = 1301
g = np.linspace(0, gmax, ng); dg = g[1]-g[0]; hg = h(g)
def model(q, a):
    rho = (np.log(q/np.pi) + np.real(digamma(0.25 + a/2 + 1j*g/2))) / (2*np.pi)
    Nbar = cumulative_trapezoid(rho, g, initial=0.0)
    assert Nbar[-1] < N, (q, Nbar[-1], N)
    th = np.pi * Nbar / N; thp = np.pi * rho / N
    j = np.arange(1, N+1)
    Sm = np.sin(np.outer(th, j))                    # ng x N
    Kdiag = (2/np.pi) * (Sm**2).sum(1)
    K = (2/np.pi) * (Sm @ Sm.T)                      # ng x ng
    w = hg * thp * dg
    one = (hg**2 * Kdiag * thp).sum() * dg           # E sum_{gamma>0} h^2
    mean = (hg * Kdiag * thp).sum() * dg             # E sum h
    var = one - (w @ (K**2) @ w)                     # Var sum_{gamma>0} h
    return one, var, mean
if __name__ == '__main__':
    print('Pbar', Pbar, 'N', N, 'h(0)', hg[0])
    for q in [5000, 12000, 20000, 40000, 80000, 160000, 320000]:
        for a in (0, 1):
            one, var, mean = model(q, a)
            tau = L0 / math.log(q/np.pi)
            print('q %7d a %d tau %.3f : E sum h^2 %.3f  Var %.3f  two-point(conn, per L) = Var - 0.5 E sum h^2 %.3f  mean %.3f' % (q, a, tau, one, var, var - 0.5*one, mean))
