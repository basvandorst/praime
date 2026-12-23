import sys; sys.argv = ['x']
exec(open('zsq_predict.py').read().split("if __name__ == '__main__':")[0])
u = 1.2; M = P ** u; alpha = 1 / M
print('alpha D_max =', alpha * D_bin.max(), ' J = sqrt(alpha D) at D = P^2/e:', math.sqrt(alpha * P * P / math.e))
# pieces of E_poisson for a = 1: squares only vs all l
lmax = min(LMAX, int(1.12 * alpha * D_bin.max()) + 1)
ls = np.arange(1, lmax + 1); Y = ls[:, None] / (alpha * D_bin[None, :]); K = phihat(Y) / sqrtD_bin[None, :]
T = Bt[ls, :].astype(np.float64) * K
sq = np.array([int(round(math.sqrt(l)))**2 == l for l in ls])
print('E_poisson(1/M) total = %.6g   squares part = %.6g   nonsquares = %.6g   (units: before /alpha; alpha = %.3g)' % (T.sum(), T[sq].sum(), T[~sq].sum(), alpha))
print('expected boundary term  -Phihat(0)/2 * sum_{p!=p} w w / sqrt(D)  ~ -%.6g' % (phihat(np.array([0.0]))[0] / 2 * (Bt[1, :].astype(float) / sqrtD_bin).sum()))
print('l = 1 row: sum_bin B(1,bin) Phihat / sqrtD = %.6g; Phihat(0) = %.4f' % (T[0].sum(), phihat(np.array([0.0]))[0]))
print('first 12 l terms:', [round(float(T[i].sum()), 4) for i in range(12)])
print('E_poisson function value:', E_poisson(alpha, Bt), ' with B2:', E_poisson(2 * alpha, B2t))
print('den =', N * (4 / math.pi**2) * M * 3 * math.sqrt(math.pi / 2), ' W^2 =', w.sum()**2)
