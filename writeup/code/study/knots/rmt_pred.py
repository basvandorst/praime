# RMT (USp, Katz-Sarnak) prediction for E_k[S(k)^2] with the exact smooth zero density of each L-function, versus exact and kernel law.
#   Z = sum_{gamma>0} f(gamma), f(g) = -2A cos(g y0) e^{-g^2 s^2/2}; unfolded u = N+(gamma) = (g/2pi) log(q g/(2 pi e)) + 1/8.
#   E[Z] = int f rho1 du,  E[Z^2] = int f^2 rho1 du + int int f f' rho2 du du',  rho1(u) = 1 - sin(2 pi u)/(2 pi u),  rho2 = rho1 rho1' - (S(u-u') - S(u+u'))^2.
import sys, math, numpy as np
npz = sys.argv[1]; X0 = float(sys.argv[2]); S_ = float(sys.argv[3]); NU = int(sys.argv[4]) if len(sys.argv) > 4 else 300
dat = np.load(npz, allow_pickle=True); k = dat['k']; M = float(dat['M']); T = float(dat['T'])
ef = np.load(npz.replace('.npz', '_ef_X%d.npz' % int(X0))); S_ex = ef['S_ex']; c = ef['c']; w = ef['w']; Zs1 = ef['Zs1']; Zs2 = ef['Zs2']; Den = w.sum()
y0 = math.log(X0); A = S_ * math.sqrt(2 * math.pi); E = lambda x: (w * x).sum() / Den
Sc = lambda t: np.sinc(t)  # sin(pi t)/(pi t)
umax = 14.0  # unfolded cutoff ~ zeros with gamma up to ~ where f negligible: f ~ e^{-g^2 s^2/2}: g <= 8 -> u <= N(8) ~ 10 at q ~ 1e4
u = (np.arange(NU) + 0.5) * umax / NU; du = umax / NU; rho1 = 1 - np.sinc(2 * u)  # np.sinc(x) = sin(pi x)/(pi x) -> sin(2 pi u)/(2 pi u) = sinc(2u)
U, Up = np.meshgrid(u, u, indexing='ij'); rho2 = np.outer(rho1, rho1) - (Sc(U - Up) - Sc(U + Up)) ** 2
def gamma_of_u(q, uu):  # invert N+(g) = uu by Newton
    g = 2 * math.pi * np.maximum(uu - 0.125, 1e-3) / max(math.log(q / (2 * math.pi)), 1.0)
    for _ in range(40):
        N = (g / (2 * math.pi)) * np.log(q * g / (2 * math.pi * math.e)) + 0.125; dN = np.log(q * g / (2 * math.pi)) / (2 * math.pi)
        g = np.maximum(g - (N - uu) / dN, 1e-6)
    return g
EZ1 = np.zeros(len(k)); EZ2 = np.zeros(len(k)); EZZ1 = np.zeros(len(k)); EZZ2 = np.zeros(len(k)); D1 = np.zeros(len(k)); D2 = np.zeros(len(k))
for i, kk in enumerate(k):
    for q, EZ, EZZ, DD in ((int(kk), EZ1, EZZ1, D1), (4 * int(kk), EZ2, EZZ2, D2)):
        g = gamma_of_u(q, u); f = -2 * A * np.cos(g * y0) * np.exp(-g * g * S_ * S_ / 2)
        EZ[i] = (f * rho1).sum() * du; DD[i] = (f * f * rho1).sum() * du; EZZ[i] = DD[i] + (np.outer(f, f) * rho2).sum() * du * du
# RMT: the two L-functions independent -> E[Zs1 Zs2] = E[Zs1] E[Zs2]
EZ = 0.5 * (EZ1 + EZ2); ES2_rmt = 0.25 * (EZZ1 + EZZ2) + 0.5 * EZ1 * EZ2 + 2 * EZ * c + c * c
print('X0 = %.0f (X0/M = %.3f), s = %.2f, NU = %d' % (X0, X0 / M, S_, NU))
print('  E[S^2]: exact %.4f   RMT %.4f   (kernel law: see zeros_ef log)' % (E(S_ex ** 2), E(ES2_rmt)))
print('  E[Zs1]: true %.4f RMT %.4f | E[Zs2]: true %.4f RMT %.4f | E[Zs1^2]: true %.4f RMT %.4f (diag %.4f) | E[Zs2^2]: true %.4f RMT %.4f (diag %.4f) | E[Zs1 Zs2]: true %.4f RMT(indep) %.4f' % (E(Zs1), E(EZ1), E(Zs2), E(EZ2), E(Zs1 ** 2), E(EZZ1), E(D1), E(Zs2 ** 2), E(EZZ2), E(D2), E(Zs1 * Zs2), E(EZ1 * EZ2)))
