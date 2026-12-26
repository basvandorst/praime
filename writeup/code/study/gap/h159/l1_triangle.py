# L^1 norm of the Fourier coefficients of a triangle |u| < t - c, c < t <= c + s on the torus,
# summed over the box |r|,|r'| <= 1/(eps s): check O(log^2(1/eps)) and independence of s.
import numpy as np, json
N = 2048
res = {}
for s in [0.04, 0.01]:
    c = 0.3
    t = (np.arange(N) + 0.5)/N; u = (np.arange(N) + 0.5)/N
    T, U = np.meshgrid(t, u, indexing='ij')
    Uc = np.minimum(U, 1 - U)  # distance to 0 mod 1
    ind = ((T > c) & (T <= c + s) & (Uc < T - c)).astype(float)
    F = np.fft.fft2(ind) / N**2          # coefficients at (r, r') with r,r' in [0,N) ~ [-N/2, N/2)
    r = np.fft.fftfreq(N, 1.0/N)
    R, Rp = np.meshgrid(r, r, indexing='ij')
    row = {}
    for eps in [0.3, 0.1, 0.03, 0.01]:
        B = 1.0/(eps*s)
        if B > N/2 - 1: continue
        box = (np.abs(R) <= B) & (np.abs(Rp) <= B)
        l1 = float(np.abs(F[box]).sum())
        row[str(eps)] = dict(B=B, L1=l1, L1_over_log2=l1/np.log(1/eps)**2, L1_over_log=l1/np.log(1/eps), measure=float(ind.mean()))
    res[str(s)] = row
    print(s, json.dumps(row, indent=1))
json.dump(res, open('l1_triangle.json','w'), indent=1)
