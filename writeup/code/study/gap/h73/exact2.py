"""Second, careful computation of A = int_0^8 lam^(-1/3) E and B = int_0^8 lam^(-1/3) P_edge, all kinks split.
E(lam) = (4 sqrt2/3) lam^(-1/2) - 1 + lam/24 + (lam/8) G(8/lam),  G(mu) = int_0^1 (1 - sqrt t)(sqrt(t+mu) - 1) dt.
P(lam) = int_{lam/8}^{min(lam/2,1)} (2 sqrt(2 phi/lam) - 1) dphi + (1 - min(lam/2,1))^+  +  (lam/8) int_0^1 (1-sqrt t) min(sqrt(t+8/lam) - 1, 1) dt."""
import mpmath as mp
mp.mp.dps = 30
one3 = mp.mpf(1)/3
def G(mu): return mp.quad(lambda t: (1-mp.sqrt(t))*(mp.sqrt(t+mu)-1), [0, 1])
def E(lam): return 4*mp.sqrt(2)/3/mp.sqrt(lam) - 1 + lam/24 + lam/8*G(8/lam)
def P(lam):
    hi = min(lam/2, mp.mpf(1))
    first = mp.quad(lambda p: 2*mp.sqrt(2*p/lam) - 1, [lam/8, hi]) + max(1 - hi, 0)
    mu = 8/lam; pts = [mp.mpf(0), mp.mpf(1)]
    if 3 < mu < 4: pts = [mp.mpf(0), 4 - mu, mp.mpf(1)]
    second = lam/8*mp.quad(lambda t: (1-mp.sqrt(t))*min(mp.sqrt(t+mu)-1, 1), pts)
    return first + second
w = lambda l: l**(-one3)
cuts = [mp.mpf(0), mp.mpf(1), mp.mpf(2), mp.mpf(8)/3, mp.mpf(4), mp.mpf(8)]
A = mp.fsum(mp.quad(lambda l: w(l)*E(l), [cuts[i], cuts[i+1]]) for i in range(len(cuts)-1))
B = mp.fsum(mp.quad(lambda l: w(l)*P(l), [cuts[i], cuts[i+1]]) for i in range(len(cuts)-1))
B02 = mp.quad(lambda l: w(l)*P(l), [0, 1, 2])
B0 = mp.mpf(3)/2*mp.mpf(2)**(mp.mpf(2)/3) - mp.mpf(3)/20*mp.mpf(2)**(mp.mpf(5)/3)
print("A =", A); print("B =", B, " B(0,2) =", B02, " closed =", B0)
Delta = A - B; I = mp.mpf('2.712520')
print("Delta =", Delta, " I_B =", I + Delta, " C_B =", 2*(I+Delta)/mp.pi**2, " c'_B =", 2**one3*2*(I+Delta)/mp.pi**2, " B/V =", (I+Delta)/I)
# spot checks of E and P at lambda = 0.5, 2, 4, 7 (compare cmp.py MC)
for l in (mp.mpf('0.5'), 2, 4, 7): print("lam", l, "E", mp.nstr(E(mp.mpf(l)), 8), "P", mp.nstr(P(mp.mpf(l)), 8))
