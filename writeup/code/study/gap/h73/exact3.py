"""Third pass: substitution lam = u^6 removes the endpoint singularity (lam^(-1/3) dlam = 6 u^3 du), all kinks split."""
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
    return first + lam/8*mp.quad(lambda t: (1-mp.sqrt(t))*min(mp.sqrt(t+mu)-1, 1), pts)
ucuts = [mp.mpf(c)**(mp.mpf(1)/6) for c in (0, 1, 2, mp.mpf(8)/3, 4, 8)]
def lamint(f): return mp.fsum(mp.quad(lambda u: 6*u**3*f(u**6), [ucuts[i], ucuts[i+1]]) for i in range(len(ucuts)-1))
print("test int_0^1 lam^(-5/6) (=6):", lamint(lambda l: 1/mp.sqrt(l)) - mp.quad(lambda u: 6*u**3/u**3, [1, 8**(mp.mpf(1)/6)]))
A = lamint(E); B = lamint(P)
S = mp.mpf(8)**(mp.mpf(2)/3)*mp.quad(lambda mu: mu**(-mp.mpf(8)/3)*G(mu), [1, 4, 16, mp.inf])
print("A =", A, " 10.8 + S =", mp.mpf('10.8') + S)
print("B =", B)
Delta = A - B; I = mp.mpf('2.712520')
print("Delta =", Delta, " I_B =", I + Delta, " C_B =", 2*(I+Delta)/mp.pi**2, " c'_B =", 2**one3*2*(I+Delta)/mp.pi**2, " B/V =", (I+Delta)/I)
