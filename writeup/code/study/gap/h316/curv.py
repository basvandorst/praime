import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, kl

# Claim: G's mean square at small m is carried by NEAR-RESONANT runs,
# ||m beta_r|| < 1/L_r, whose coherence the true sum destroys because the
# within-run phase drift |f''| l^2 = 1.21 m Y^(-1/6) exceeds the resonance
# width 1/L ~ 1/(2.1 Y^(1/6)) for essentially every m >= 1.
out = {}
for Y in (10**8, 10**10):
    P = kl.prep(Y); L = P['L']; th = P['th_b']; n = P['N']
    row = []
    for (a, b) in ((4, 8), (128, 256), (1024, 2048)):
        ms = np.arange(a+1, b+1)[:64]
        tot = res = 0.0; frac_runs = []
        for m in ms:
            ph = m*th; t = np.abs(ph - np.rint(ph))            # ||m beta||
            den = np.sin(np.pi*ph); small = np.abs(den) < 1e-12
            geo = np.where(small, L, np.sin(np.pi*ph*L)/np.where(small, 1.0, den))
            resn = t < 1.0/L
            tot += (geo**2).sum(); res += (geo[resn]**2).sum()
            frac_runs.append(resn.mean())
        # predicted drift vs resonance width
        drift = 1.21*ms.mean()*Y**(-1/6); width = 1.0/L.mean()
        row.append(dict(a=int(a), share_res=float(res/tot), frac_runs=float(np.mean(frac_runs)),
                        drift=float(drift), width=float(width), ratio=float(drift/width)))
        print('Y=%-9g m~(%4d,%4d]: resonant runs %5.2f%% carry %5.1f%% of sum|D|^2 ; '
              'drift %.4f vs resonance width %.4f -> drift/width = %6.1f'
              % (Y, a, b, 100*row[-1]['frac_runs'], 100*row[-1]['share_res'],
                 drift, width, drift/width))
    out[str(Y)] = row
json.dump(out, open('curv.json','w'), indent=1)
print('\n0.85 Y^(1/6) (350 threshold) vs the resonance threshold m > 1/(1.21*2.1) = %.2f' % (1/(1.21*2.1)))
