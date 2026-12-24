# Height-binned covariance matrix of the zero sums: Z_a = sum of f(gamma) over zeros of both L-functions in height bin a; true vs USp RMT (exact density, independent L).
# Prints the centred covariances C_ab = E[Z_a Z_b] - E[Z_a]E[Z_b] (true, RMT, excess) and the means E[Z_a] (true, RMT).
import sys, math, numpy as np
npz = sys.argv[1]; X0 = float(sys.argv[2]); S_ = float(sys.argv[3]); ED = [float(x) for x in sys.argv[4:]] or [0, 1, 2, 3, 5, 8, 14]
dat = np.load(npz, allow_pickle=True); k = dat['k']; Z1 = dat['Z1']; Z2 = dat['Z2']; M = float(dat['M'])
w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Den = w.sum(); E = lambda x: (w * x).sum() / Den
y0 = math.log(X0); A = S_ * math.sqrt(2 * math.pi); fz = lambda g: -2 * A * np.cos(g * y0) * np.exp(-g * g * S_ * S_ / 2)
NU = 300; umax = 14.0; u = (np.arange(NU) + 0.5) * umax / NU; du = umax / NU; rho1 = 1 - np.sinc(2 * u)
U, Up = np.meshgrid(u, u, indexing='ij'); rho2c = -(np.sinc(U - Up) - np.sinc(U + Up)) ** 2   # connected part
def gamma_of_u(q, uu):
    g = 2 * math.pi * np.maximum(uu - 0.125, 1e-3) / max(math.log(q / (2 * math.pi)), 1.0)
    for _ in range(40):
        N = (g / (2 * math.pi)) * np.log(q * g / (2 * math.pi * math.e)) + 0.125; dN = np.log(q * g / (2 * math.pi)) / (2 * math.pi)
        g = np.maximum(g - (N - uu) / dN, 1e-6)
    return g
B = len(ED) - 1; Zt = np.zeros((len(k), B)); Mr = np.zeros((len(k), B)); Cr = np.zeros((len(k), B, B))
for i, kk in enumerate(k):
    for z, q in ((Z1[i], int(kk)), (Z2[i], 4 * int(kk))):
        g = gamma_of_u(q, u); f = fz(g)
        for a in range(B):
            sel = (z >= ED[a]) & (z < ED[a + 1]); Zt[i, a] += 0.5 * fz(z[sel]).sum()
            ia = ((g >= ED[a]) & (g < ED[a + 1])).astype(float); fa = f * ia; Mr[i, a] += 0.5 * (fa * rho1).sum() * du
            for b in range(B):
                ib = ((g >= ED[b]) & (g < ED[b + 1])).astype(float); fb = f * ib
                Cr[i, a, b] += 0.25 * ((fa * fb * rho1).sum() * du + (np.outer(fa, fb) * rho2c).sum() * du * du)   # independent L: covariance adds
Ct = np.zeros((B, B)); 
for a in range(B):
    for b in range(B): Ct[a, b] = E(Zt[:, a] * Zt[:, b]) - E(Zt[:, a]) * E(Zt[:, b])
CR = np.array([[E(Cr[:, a, b]) for b in range(B)] for a in range(B)])
print('M = %.0f, X0 = %.0f (X0/M = %.3f), s = %.2f; height bins %s' % (M, X0, X0 / M, S_, ED))
print('means E[Z_a]: true %s | RMT %s' % (np.round([E(Zt[:, a]) for a in range(B)], 3), np.round([E(Mr[:, a]) for a in range(B)], 3)))
print('mean of Z: true %.4f RMT %.4f; total variance: true %.4f RMT %.4f excess %+.4f' % (E(Zt.sum(1)), E(Mr.sum(1)), Ct.sum(), CR.sum(), Ct.sum() - CR.sum()))
np.set_printoptions(precision=3, suppress=True, linewidth=150)
print('covariance true:\n', Ct); print('covariance RMT:\n', CR); print('excess (true - RMT):\n', Ct - CR)
print('row sums of excess (bin a with everything):', np.round((Ct - CR).sum(1), 3))
