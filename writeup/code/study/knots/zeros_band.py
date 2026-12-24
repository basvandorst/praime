# Stationary-phase test: per modulus k split the zeros at the predicted height gamma*(k) = 2 pi e X0 / k into a band |log(gamma/gamma*)| < delta and the rest.
# True zeros vs USp RMT (exact density, independent L-functions) for E[Z_band^2], 2E[Z_band Z_rest], E[Z_rest^2], E[Z_band]; Z = (Zs1 + Zs2)/2.
import sys, math, numpy as np
npz = sys.argv[1]; X0 = float(sys.argv[2]); S_ = float(sys.argv[3]); DEL = [float(x) for x in sys.argv[4:]] or [0.5]
dat = np.load(npz, allow_pickle=True); k = dat['k']; Z1 = dat['Z1']; Z2 = dat['Z2']; M = float(dat['M'])
w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Den = w.sum(); E = lambda x: (w * x).sum() / Den
y0 = math.log(X0); A = S_ * math.sqrt(2 * math.pi); fz = lambda g: -2 * A * np.cos(g * y0) * np.exp(-g * g * S_ * S_ / 2)
NU = 300; umax = 14.0; u = (np.arange(NU) + 0.5) * umax / NU; du = umax / NU; rho1 = 1 - np.sinc(2 * u)
U, Up = np.meshgrid(u, u, indexing='ij'); rho2 = np.outer(rho1, rho1) - (np.sinc(U - Up) - np.sinc(U + Up)) ** 2
def gamma_of_u(q, uu):
    g = 2 * math.pi * np.maximum(uu - 0.125, 1e-3) / max(math.log(q / (2 * math.pi)), 1.0)
    for _ in range(40):
        N = (g / (2 * math.pi)) * np.log(q * g / (2 * math.pi * math.e)) + 0.125; dN = np.log(q * g / (2 * math.pi)) / (2 * math.pi)
        g = np.maximum(g - (N - uu) / dN, 1e-6)
    return g
gstar = 2 * math.pi * math.e * X0 / k
print('M = %.0f, X0 = %.0f (X0/M = %.3f), s = %.2f; gamma* = 2 pi e X0/k ranges %.2f..%.2f (median %.2f); %d moduli' % (M, X0, X0 / M, S_, gstar.min(), gstar.max(), np.median(gstar), len(k)))
for d in DEL:
    tb = np.zeros((len(k), 2)); tr = np.zeros((len(k), 2)); rb = np.zeros((len(k), 2)); rr = np.zeros((len(k), 2)); rbb = np.zeros((len(k), 2)); rrr = np.zeros((len(k), 2)); rbr = np.zeros((len(k), 2))
    for i, kk in enumerate(k):
        lo, hi = gstar[i] * math.exp(-d), gstar[i] * math.exp(d)
        for j, (z, q) in enumerate(((Z1[i], int(kk)), (Z2[i], 4 * int(kk)))):
            inb = (z >= lo) & (z <= hi); tb[i, j] = fz(z[inb]).sum(); tr[i, j] = fz(z[~inb]).sum()
            g = gamma_of_u(q, u); f = fz(g); ib = ((g >= lo) & (g <= hi)).astype(float); fb = f * ib; fr = f * (1 - ib)
            rb[i, j] = (fb * rho1).sum() * du; rr[i, j] = (fr * rho1).sum() * du
            rbb[i, j] = (fb * fb * rho1).sum() * du + (np.outer(fb, fb) * rho2).sum() * du * du
            rrr[i, j] = (fr * fr * rho1).sum() * du + (np.outer(fr, fr) * rho2).sum() * du * du
            rbr[i, j] = (fb * fr * rho1).sum() * du + (np.outer(fb, fr) * rho2).sum() * du * du
    Zb = tb.mean(1); Zr = tr.mean(1)  # (Zs1+Zs2)/2
    # RMT, independent L: E[Zb^2] = (rbb1 + rbb2)/4 + rb1 rb2 / 2 ; E[Zb Zr] = (rbr1 + rbr2)/4 + (rb1 rr2 + rb2 rr1)/4 ; E[Zr^2] likewise
    Rbb = (rbb[:, 0] + rbb[:, 1]) / 4 + rb[:, 0] * rb[:, 1] / 2; Rrr = (rrr[:, 0] + rrr[:, 1]) / 4 + rr[:, 0] * rr[:, 1] / 2
    Rbr = (rbr[:, 0] + rbr[:, 1]) / 4 + (rb[:, 0] * rr[:, 1] + rb[:, 1] * rr[:, 0]) / 4
    nb = np.mean([((Z1[i] >= gstar[i] * math.exp(-d)) & (Z1[i] <= gstar[i] * math.exp(d))).sum() for i in range(len(k))])
    print('delta = %.2f (mean zeros in band per L: %.2f)' % (d, nb))
    print('   component      true      RMT     excess')
    for name, t, r in (('E[Zb^2]', E(Zb * Zb), E(Rbb)), ('2E[Zb Zr]', 2 * E(Zb * Zr), 2 * E(Rbr)), ('E[Zr^2]', E(Zr * Zr), E(Rrr)), ('E[Z^2]', E((Zb + Zr) ** 2), E(Rbb + 2 * Rbr + Rrr))):
        print('   %-10s %8.4f %8.4f %+8.4f' % (name, t, r, t - r))
    print('   E[Zb] true %.4f RMT %.4f | E[Zr] true %.4f RMT %.4f | cross-L band: E[Zb1 Zb2]/2 true %.4f RMT %.4f' % (E(Zb), E((rb[:, 0] + rb[:, 1]) / 2), E(Zr), E((rr[:, 0] + rr[:, 1]) / 2), E(tb[:, 0] * tb[:, 1]) / 2, E(rb[:, 0] * rb[:, 1]) / 2))
