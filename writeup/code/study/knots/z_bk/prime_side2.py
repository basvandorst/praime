# Prime side: S_m (sharp cell) and S_m^W (Gaussian window in log p) for all odd non-square m in the band; profiles in kernel units.
import numpy as np, math, sys
from sympy import primerange
M = 42322; LO, HI = int(0.4*M), int(0.7*M)
Pbar = 23246.0; L0 = math.log(Pbar); sig = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
ps = np.array([p for p in primerange(2000, 240000) if p % 4 == 1])
W = np.exp(-(np.log(ps) - L0)**2 / (2*sig**2)); Ws = ((ps >= LO) & (ps < HI)).astype(float)
print('primes 1 mod 4 in [1000,120000):', len(ps), ' cell primes:', int(Ws.sum()), ' sum W =', W.sum(), ' sum W^2 =', (W**2).sum())
# Legendre (p/m) for odd m via Jacobi: (p/m) = (m/p) since p = 1 mod 4; m mod p residue table per prime
mlo, mhi = 6900, 163000
ms = np.arange(mlo | 1, mhi, 2)
# chi[p-index, m-index] = (m/p) via Euler criterion pow(m, (p-1)/2, p) -- vectorised per prime
S_sharp = np.zeros(len(ms)); S_W = np.zeros(len(ms)); diag_W = (W**2).sum()
for i, p in enumerate(ps):
    r = ms % p
    # quadratic residues mod p: table
    qr = np.zeros(p, dtype=np.int8); sq = (np.arange(1, p)**2) % p; qr[sq] = 1; qr = 2*qr - 1; qr[0] = 0
    ch = qr[r].astype(float)
    S_sharp += Ws[i] * ch; S_W += W[i] * ch
# exclude squares and m with gcd issues (m divisible by p in cell: chi=0 handled)
r_ = np.floor(np.sqrt(ms)).astype(np.int64); issq = (r_*r_ == ms)
keep = ~issq
np.savez('prime_side_sig%.2f.npz' % sig, ms=ms[keep], S_sharp=S_sharp[keep], S_W=S_W[keep], Ws=Ws, W=W, ps=ps, sig=sig, diag_W=diag_W)
pi_cell = Ws.sum()
edges = [0.3,0.4,0.5,0.7,0.9,1.1,1.4,1.8,2.2,2.8,3.5,4.5,5.5,7.0]
unit = pi_cell / Pbar
print('bin m/Pbar      n   sharp units  err |  W units  err   (W: (S_W^2 - sumW^2)/sumW^2 / unit)')
for a, b in zip(edges[:-1], edges[1:]):
    sel = keep & (ms >= a*Pbar) & (ms < b*Pbar)
    d1 = (S_sharp[sel]**2 - pi_cell) / pi_cell; d2 = (S_W[sel]**2 - diag_W) / diag_W
    print('[%4.2f,%4.2f) %6d  %7.2f %5.2f | %7.2f %5.2f' % (a, b, sel.sum(), d1.mean()/unit, d1.std()/math.sqrt(sel.sum())/unit, d2.mean()/unit, d2.std()/math.sqrt(sel.sum())/unit))
