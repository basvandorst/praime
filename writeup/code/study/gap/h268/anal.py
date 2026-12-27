import sys, json, math
import numpy as np
from sympy import divisor_count
from scipy import stats

def boot(a, f, n=2000, seed=1):
    rng = np.random.default_rng(seed); a = np.asarray(a, float)
    return float(np.std([f(rng.choice(a, len(a))) for _ in range(n)]))

d = json.load(open(sys.argv[1])); Y = d['Y']; P = d['pieces']
ell = np.array([p['ell'] for p in P], float)
M = np.array([p['Mst'] for p in P], float)
reached = np.array([p['reached'] for p in P])
nexc = np.array([p['n_exc'] for p in P], float)
nint = np.array([p['n_int'] for p in P], float)
print(f"Y={Y:.3e}  pieces={len(P)}  ell {ell.min():.0f}..{ell.max():.0f}  "
      f"sum ell={ell.sum():.0f}  not-reached={int((~reached).sum())}")
# P1
q4 = Y**0.25
print(f"P1: max ell / Y^(1/4) = {ell.max()/q4:.4f}   (Y^(1/12)={Y**(1/12):.4f}) "
      f" median ell/Y^(1/4) = {np.median(ell)/q4:.4f}")
# P3  (only pieces whose M was reached inside the cap)
ok = reached
rat = M[ok]/ell[ok]
sl, ic, r, _, se = stats.linregress(np.log(ell[ok]), np.log(M[ok]))
print(f"P3: median M/ell = {np.median(rat):.4f} +- {boot(rat, np.median):.4f} "
      f" exponent = {sl:.4f} +- {se:.4f}  r={r:.3f}  "
      f"max/median M = {M[ok].max()/np.median(M[ok]):.1f}")
# P2
dsum = sum(int(divisor_count(Y+i)) for i in (-1, 0, 1))
print(f"P2: total exceptions = {int(nexc.sum())}  vs d(Y-1)+d(Y)+d(Y+1) = {dsum}"
      f"  ratio = {nexc.sum()/dsum:.2f}   mean per piece = {nexc.mean():.2f}"
      f" +- {boot(nexc, np.mean):.2f}")
print(f"P2b: total exact-integer points = {int(nint.sum())} on "
      f"{int((nint>0).sum())} pieces; x0|Y pieces = {sum(p['x0_div'] for p in P)}")
# expected 2 ell / M
pred = 2*ell[ok]/M[ok]
print(f"     n_exc / (2 ell/M) = {np.median(nexc[ok]/pred):.3f}"
      f" +- {boot(nexc[ok]/pred, np.median):.3f}")
# P4 positions
obs = np.zeros(10); exp = np.zeros(10)
for p in P:
    n = p['n_exc']
    if n == 0: continue
    L = p['ell']; sizes = np.zeros(10)
    for t in range(L): sizes[min(9, (10*t)//L)] += 1
    obs += np.array(p['exc_hist']); exp += sizes*(n/L)
chi = float(((obs-exp)**2/exp).sum())
print(f"P4: {int(obs.sum())} positions, chi2={chi:.2f} dof=9 "
      f"p={1-stats.chi2.cdf(chi, 9):.4f}  (null = bin occupancy, not uniform)")
z = [p for p in P if p['x0_div']]
print(f"P4b: x0|Y pieces: {[(p['x0'], p['exc_t_head'][:3], p['n_int']) for p in z][:6]}")
print(f"P5: median err at M=200 (ell>=400) = "
      f"{np.median([p['err200'] for p in P if p['ell']>=400]):.3f}")
