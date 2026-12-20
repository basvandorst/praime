import math,datetime,os,sys,warnings
warnings.filterwarnings("ignore")
exec(open('ana.py').read().replace('print(f"','0 and print(f"'))
tr=list(rows)
SIG_DEV=0.0045
def wls(basis,sd):
    n=len(basis(tr[0][0]))
    M=[[0]*n for _ in range(n)];b=[0]*n
    for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr:
        s2=sd**2+se**2+(6.5/math.sqrt(x))**2; y=k-m0; f=[g*w1 for g in basis(x)]
        for i in range(n):
            b[i]+=f[i]*y/s2
            for j in range(n):M[i][j]+=f[i]*f[j]/s2
    if n==1: return [b[0]/M[0][0]]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    return [(M[1][1]*b[0]-M[0][1]*b[1])/det,(-M[1][0]*b[0]+M[0][0]*b[1])/det]
B=wls(lambda x:[1/math.log(x)],SIG_DEV)[0]
a,bb=wls(lambda x:[1.0,1/math.log(x)],SIG_DEV)
c0=wls(lambda x:[1.0],SIG_DEV)[0]
models=[('M_const',lambda x:3.0,'c = 3 (C1_int, no parameter)'),('M_B',lambda x:B/math.log(x),f'c = B/log x, B = {B:.4f} (one constant, training WLS)'),('M_ab',lambda x:a+bb/math.log(x),f'c = a + b/log x, a = {a:.4f}, b = {bb:.4f} (two constants, training WLS)'),('M_c0',lambda x:c0,f'c = c0 = {c0:.4f} (constant fitted to training, secondary)')]
def stats(f):
    res=[k-m0-f(x)*w1 for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr]
    chi=sum(r*r/(SIG_DEV**2+se**2+(6.5/math.sqrt(x))**2) for r,(x,k,t3,t4,se,w1,m0,c,sc,_,_) in zip(res,tr))
    return math.sqrt(sum(r*r for r in res)/len(res)),chi
new=[int(v) for v in sys.argv[1:]]
pred=[]
for x in new:
    h=rd(f'hl/hl{x}.txt'); D=diag_th(x)
    t3=h['n3x2_hl']/D; t4=h['d4_est']/D; w1=2*h['sumS2W']/D; smc=h['d4_se']/D
    m0=1+t3+t4
    sD=abs(m0+3*w1-1)*5e-4; spp=6.5/math.sqrt(x)
    s=math.sqrt(SIG_DEV**2+smc**2+sD**2+spp**2)
    pred.append((x,t3,t4,w1,m0,smc,s,[m0+f(x)*w1 for _,f,_ in models],[f(x) for _,f,_ in models]))
def sep(i,j):
    return math.sqrt(sum(((p[7][i]-p[7][j])/p[6])**2 for p in pred))
o=[]
o.append(f"# X5 predictions: does the per-tuple excess c stay at 3 or decay? (registered {datetime.datetime.utcnow().strftime('%Y-%m-%d %H:%M:%S UTC')})\n\n")
o.append("""## Status at registration

* Prime data exists only for x <= 2^25 and x = 1e7, 2e7, 3e7 (X1, all training now). No prime data at any x listed
  below has been computed. The theory side for the new x (hl/hl*.txt: singular-series sums and the four-point HL by
  sampling, no prime data) was computed before this file.
* Definitions are those of PREDICTIONS_x1.md unchanged (f = Lambda on odd n <= x, R(h) for all even h < x, E = R - S(h)(x-h),
  D the exact diagonal, kappa = sum E^2 / D, Z-type model kappa = 1 + T3 + T4 + c W1/D, W1 = 2 sum S^2 (x-h)).
* Corrections to X1 found here (THEORY_x5.md section 3): T3_HL had a factor-2 bug in hl4.c (T3 low by 0.0003 at 2^25),
  the four-point tables were float (bias in T4 growing like x/log^2 x), C4' tail error. All training T3/T4 below are
  recomputed with hl6.c (double tables, exact divisor expansion, regression estimator). The training kappa values are
  the X1 ones (the new block engine reproduces kappa(2^22..2^24) to all 9 printed digits, see gate/).

## Corrected training table (T3, T4, W1 normalized by the data diagonal; c = (kappa - M0)/(W1/D))

| x | kappa | T3 | T4 (se) | W1/D | M0 | c |
|---|---|---|---|---|---|---|
""")
for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr:
    o.append(f"| {x} | {k:.5f} | {t3:.5f} | {t4:.5f} ({se:.5f}) | {w1:.5f} | {m0:.5f} | {c:.3f} +- {sc:.3f} |\n")
o.append(f"""
Training fits: weighted least squares in kappa units with the X1 tolerance convention, sigma_i^2 = sigma_dev^2 +
se_i^2 + (6.5/sqrt x)^2 (the prime-power term at full size, so 2^16..2^19 carry little weight).
sigma_dev = {SIG_DEV}: rms residual of the training about the best two-constant fit (0.0041) inflated by sqrt(13/11);
it holds the zero (psi) noise plus the training MC error. Training rms / chi2 (13 points) per model:
""" + "".join(f"{nm} rms {stats(f)[0]:.5f} chi2 {stats(f)[1]:.2f}; " for nm,f,_ in models) + """
With the prime-power term downweighting small x, training alone does not separate the models (the corrected c values
fall from 3.4 at 2^16 to 2.5-3.1 at 2^23..3e7; X1 reported this as the open question).

## Models (all constants fixed from training only)

""")
for nm,f,desc in models: o.append(f"* {nm}: {desc}\n")
o.append("""* M0 (c = 0) is reported only (excluded in X1 by 6-7 sigma).

Theory status (THEORY_x5.md): no derivation of 3 per tuple over Z was found; the identity E[sum E^2] = Z + (c4 - b2) W1
shows the excess is a per-tuple constant minus the per-pair one, and the boundary constants cancel. M_const is the
F_2[t] transfer (exact there); M_B is the relative-1/log x secondary-term reading; M_ab is the empirical training
shape (constant plus 1/log x).

## Predictions (BLIND)

Error budget per x: sigma^2 = sigma_dev^2 + sigma_MC^2 + sigma_D^2 + sigma_pp^2, sigma_D = |Z - 1| x 5e-4 (smooth
diagonal D_th used in the predictions), sigma_pp = 6.5/sqrt(x).

| x | T3 | T4 | W1/D_th | M0 | sigma_MC | sigma | M_const | M_B | M_ab | M_c0 | c: const / B / ab / c0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
""")
for x,t3,t4,w1,m0,smc,s,ks,cs in pred:
    o.append(f"| {x} | {t3:.5f} | {t4:.5f} | {w1:.5f} | {m0:.5f} | {smc:.5f} | {s:.5f} | {ks[0]:.5f} | {ks[1]:.5f} | {ks[2]:.5f} | {ks[3]:.5f} | {cs[0]:.3f} / {cs[1]:.3f} / {cs[2]:.3f} / {cs[3]:.3f} |\n")
o.append("\nExpected separation (stated before computing): sqrt(sum_x ((pred_i - pred_j)/sigma)^2), treating x as independent:\n\n")
names=[m[0] for m in models]
for i in range(4):
    for j in range(i+1,4):
        o.append(f"* {names[i]} vs {names[j]}: {sep(i,j):.2f} sigma\n")
o.append(f"""
## Decision rule

* For each model: chi2_m = sum over the new x of ((kappa - pred_m)/sigma)^2 (n = {len(pred)} points).
* A model is REJECTED if chi2_m > {[0,6.63,9.21,11.34,13.28,15.09][len(pred)]:.2f} (the 99 percent point of chi2 with n = {len(pred)}).
* Primary race M_const vs M_B and M_const vs M_ab: the model with the lower chi2 WINS if
  chi2_loser - chi2_winner >= 4 (2 sigma); otherwise UNDECIDED between them. If both are rejected, neither wins.
* Equivalent summary: mean c over the new x, c_bar = mean((kappa - M0)/(W1/D_th)), with sigma(c_bar) =
  sqrt(sum (sigma/(W1/D_th))^2)/n, reported against each model's mean predicted c.
* Gates before any verdict: block engine equals the direct engine at 2^22, 2^23, 2^24 (kappa to all printed digits:
  done, gate/); at every new x sum_h R(h) equals (psi_odd^2 - sum f^2)/2 to 1e-12 relative.
* Secondary (no verdict weight): D/D_th - 1, tX, per-class E^2 shares.
""")
open('PREDICTIONS_x5.md','w').write(''.join(o))
print(''.join(o))
import json
json.dump({'sig_dev':SIG_DEV,'models':names,'pred':[{'x':x,'t3':t3,'t4':t4,'w1':w1,'m0':m0,'smc':smc,'sigma':s,'kappa':ks,'c':cs} for x,t3,t4,w1,m0,smc,s,ks,cs in pred]},open('PREDICTIONS_x5.json','w'),indent=1)
