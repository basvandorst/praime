# Family mean of the incomplete real character sum profile from Pólya's Fourier expansion, keeping the square frequencies:
#   R_all(x) = mean_D L^{-1/2} sum_{l <= L} (D/l) = (1 / (pi sqrt x)) sum_{j >= 1} sin(2 pi j^2 x) / j^2,   x = L / D   (even real characters; coprimality O(1/p) ignored)
#   R_ns(x) = R_all(x) - 1.   Compare with gprofile2.log (300 pairs per bin).
import math, numpy as np
def R_all(x, JM=20000):
    j = np.arange(1, JM + 1); return (np.sin(2 * math.pi * j * j * x) / (j * j)).sum() / (math.pi * math.sqrt(x))
data = {  # (x, measured R_all) picked from gprofile2.log across bins
    'D~1.2e5': [(2.4e-3, .570), (5.6e-3, .567), (1.3e-2, .634), (3.0e-2, .732), (7.1e-2, .689), (1.6e-1, .478), (3.8e-1, .328), (8.9e-1, -.146), (2.1, .006), (4.8, .017)],
    'D~3.6e5': [(8.3e-4, .752), (4.5e-3, .755), (1.1e-2, .781), (2.5e-2, .761), (5.7e-2, .702), (1.3e-1, .635), (3.1e-1, .653), (7.2e-1, -.360), (1.7, -.138)],
    'D~1.2e6': [(2.5e-4, .936), (1.4e-3, .929), (7.3e-3, .955), (1.7e-2, .903), (4.0e-2, .853), (9.2e-2, .729), (2.2e-1, .531), (5.0e-1, -.007)],
    'D~3.6e6': [(8.4e-5, .930), (1.1e-3, .912), (5.7e-3, .901), (1.3e-2, .894), (3.1e-2, .857), (7.2e-2, .787), (1.7e-1, .520)],
    'D~1.2e7': [(2.5e-5, .846), (7.4e-4, .866), (4.0e-3, .848), (9.3e-3, .789), (2.2e-2, .765), (5.0e-2, .731)],
    'D~3.2e7': [(9.4e-6, .609), (2.8e-4, .596), (1.5e-3, .682), (3.5e-3, .707), (8.1e-3, .648), (1.9e-2, .673)]}
print('x -> predicted R_all (Pólya squares) vs measured, per bin (se 0.01-0.09, larger at small x):')
allres = []
for bin_, pts in data.items():
    s = bin_ + ': ' + ' | '.join('x=%.1e: pred %+.3f meas %+.3f' % (x, R_all(x), m) for x, m in pts); print(s)
    allres += [(x, R_all(x), m) for x, m in pts]
allres = np.array(allres); big = allres[:, 0] >= 0.02
print('points with x >= 0.02: n = %d, rms(pred - meas) = %.3f, mean(pred - meas) = %+.3f' % (big.sum(), np.sqrt(((allres[big, 1] - allres[big, 2])**2).mean()), (allres[big, 1] - allres[big, 2]).mean()))
print('points with x < 0.02: n = %d, rms = %.3f, mean = %+.3f (prediction -> 1; bin-sample noise dominates)' % ((~big).sum(), np.sqrt(((allres[~big, 1] - allres[~big, 2])**2).mean()), (allres[~big, 1] - allres[~big, 2]).mean()))
print('landmarks: R_all(1/2) = %.4f (exact 0), R_all(1/4) = %.4f, R_all(3/4) = %.4f, min near x = %.3f: %.3f, R_all(x->0) -> %.4f' % (R_all(0.5), R_all(0.25), R_all(0.75), *min(((x, R_all(x)) for x in np.linspace(0.55, 0.95, 401)), key=lambda t: t[1]), R_all(1e-6)))
