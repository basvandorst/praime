import numpy as np, sys, math, runpy
sys.argv = ['rough26.py', '23', '8192', '524288', '8']
g = runpy.run_path('rough26.py')
s2, X, Y, Q, C, hs = g['s2'], g['X'], g['Y'], g['Q'], g['C'], g['hs']
H = X // 2
for y in (Y - X // 2, Y - X // 2 - 3000, 100000, 0):
    f = s2[y + 1:y + X + 1]
    N = 1
    while N < 2 * X: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[1:H + 1]
    main = C[1:] * (X - hs); E = R - main
    print(f"y={y}: count {f.sum():.0f} (far density*X = {g['s'].mean()*X:.0f}); E(h) for h=2,4,6,8,100,1000: {np.round(E[[1,3,5,7,99,999]],1)}; R: {np.round(R[[1,3,5,7,99,999]],1)}; main: {np.round(main[[1,3,5,7,99,999]],1)}; sum E^2 {np.sum(E**2):.4g}")
