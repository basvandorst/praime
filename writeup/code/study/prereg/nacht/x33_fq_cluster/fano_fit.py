"""Fit the measured Fano law sum E^2 / Z against ln N (task A)."""
import numpy as np, math
data = {  # (q, n): Fano
 (3,5):0.03731,(3,7):0.14784,(3,9):0.19631,(3,11):0.23899,(3,13):0.27603,
 (5,5):0.13730,(5,6):0.26480,(5,7):0.23213,(5,9):0.27609,(7,5):0.23181}
def fit(pts, intercept):
    x = np.array([n*math.log(q) for q,n in pts]); y = np.array([data[p] for p in pts])
    if intercept:
        A = np.vstack([np.ones_like(x), x]).T
    else:
        A = x[:,None]
    coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef; rms = np.sqrt(np.mean((pred-y)**2)); maxrel = np.max(np.abs(pred-y)/y)
    return coef, rms, maxrel, pred
sets = {
 "q=3, n=7..13": [(3,7),(3,9),(3,11),(3,13)],
 "q=3, n=5..13": [(3,5),(3,7),(3,9),(3,11),(3,13)],
 "q=3 n>=7 + q=5 odd n!=q (7,9)": [(3,7),(3,9),(3,11),(3,13),(5,7),(5,9)],
 "q=5 odd": [(5,5),(5,7),(5,9)],
 "all odd n, n>5": [(3,7),(3,9),(3,11),(3,13),(5,7),(5,9)],
}
for name, pts in sets.items():
    for ic in (False, True):
        coef, rms, maxrel, pred = fit(pts, ic)
        print(f"{name:34s} {'a+c lnN' if ic else 'c lnN  '}: " + (f"a={coef[0]:+.4f} c={coef[1]:.5f}" if ic else f"c={coef[0]:.5f}") + f"  rms={rms:.4f} maxrel={maxrel*100:.1f}%")
print("\nlocal slopes per ln N (q=3): ", [round((data[(3,n+2)]-data[(3,n)])/(2*math.log(3)),4) for n in (5,7,9,11)])
print("local slopes per ln N (q=5 odd):", [round((data[(5,7)]-data[(5,5)])/(2*math.log(5)),4), round((data[(5,9)]-data[(5,7)])/(2*math.log(5)),4)])
# per-n slope in n units vs FOURIER's 0.022 n, 0.035 n
print("c*ln q at c=0.0195:", 0.0195*math.log(3), 0.0195*math.log(5), 0.0195*math.log(7))
# candidate constants
cands = {"1/(16 pi)":1/(16*math.pi),"1/51":1/51,"2/pi^4":2/math.pi**4,"1/(2 e^2 pi)":1/(2*math.e**2*math.pi),"1/50":0.02,"ln2/36":math.log(2)/36,"(1-ln 2)/16":(1-math.log(2))/16, "1/(4 pi^2)":1/(4*math.pi**2),"3/(16 pi^2)":3/(16*math.pi**2)}
for k,v in cands.items(): print(f"  {k:14s} {v:.5f}")
# saturating forms: F = A (1 - B/n) and F = A - B/ln N
for name, pts in sets.items():
    x = np.array([n*math.log(q) for q,n in pts]); y = np.array([data[p] for p in pts])
    A = np.vstack([np.ones_like(x), 1/x]).T; coef, *_ = np.linalg.lstsq(A, y, rcond=None); pred = A@coef
    print(f"{name:34s} A - B/lnN: A={coef[0]:.4f} B={coef[1]:.3f} rms={np.sqrt(np.mean((pred-y)**2)):.4f} maxrel={np.max(np.abs(pred-y)/y)*100:.1f}%")
    A = np.vstack([np.ones_like(x), np.log(x)]).T; coef, *_ = np.linalg.lstsq(A, y, rcond=None); pred = A@coef
    print(f"{'':34s} a + c ln ln N: a={coef[0]:+.4f} c={coef[1]:.4f} rms={np.sqrt(np.mean((pred-y)**2)):.4f} maxrel={np.max(np.abs(pred-y)/y)*100:.1f}%")
