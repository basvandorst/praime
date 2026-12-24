# How much of the near field is fixed by the self-duality Pi = C Pi (C = cosine transform at the self-dual scale)?
# (I - P_B C P_B) Pi_B = P_B C P_out Pi_out : the near band B is determined iff no eigenvalue of P_B C P_B is 1;
# eigenvalues near 1 = directions of Pi_B that the outside does not fix (prolate-type count).
import numpy as np, math
def spectrum(a, b, n=3000):
    x = np.linspace(a, b, n); dx = x[1] - x[0]
    K = 2 * np.cos(2 * np.pi * np.outer(x, x)) * dx          # cosine transform kernel on [a,b]
    ev = np.linalg.eigvalsh((K + K.T) / 2)
    return ev
for (a, b) in [(0.3, 7.0), (0.3, 3.0), (1.2, 2.0), (0.9, 2.0), (4.2, 7.0), (0.02, 7.0)]:
    ev = spectrum(a, b)
    print('band [%.2f, %.2f]: eigenvalues > 0.99: %d, > 0.9: %d, > 0.5: %d, > 0.1: %d; largest %.4f; 2(b-a)^2 = %.1f'
          % (a, b, (ev > 0.99).sum(), (ev > 0.9).sum(), (ev > 0.5).sum(), (ev > 0.1).sum(), ev.max(), 2 * (b - a) ** 2))
