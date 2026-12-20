import math,subprocess,datetime
B=42.980417774417866; A3=232.3341871055915; C0=3.2809876482687743; SIG_DEV=0.0068
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try: d[a[0]]=float(a[1])
            except: pass
    return d
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
tr=subprocess.run(["python3","trtable.py"],capture_output=True,text=True).stdout
rows=[]
for k in (23,24,25):
    h=rd(f"blind/hl{k}.txt"); x=2**k; L=math.log(x); D=diag_th(x)
    t3=h['n3x2_hl']/D; t4=h['d4_est']/D; w1=2*h['sumS2W']/D
    m0=1+t3+t4
    smc=h['d4_se']/D; spp=6.5/math.sqrt(x); sdg=0.75*5e-4
    s=math.sqrt(SIG_DEV**2+smc**2+spp**2+sdg**2)
    rows.append(dict(k=k,t3=t3,t4=t4,w1=w1,w1e=h['w1_est']/D,m0=m0,ma=m0+3*w1,mb=m0+C0*w1,mc=m0+B/L*w1,md=m0+A3/L**3,smc=smc,spp=spp,s=s,D=D))
out=[]
out.append("# X1 predictions: normalized twin-shift energy of the rational primes vs model Z_int (registered "+datetime.datetime.utcnow().strftime("%Y-%m-%d %H:%M UTC")+")\n")
out.append("""## Status at registration

* Prime data computed so far: x = 2^10 .. 2^22 only (train/e*.txt). No prime data at x = 2^23, 2^24, 2^25 has been
  computed or looked at. The theory side for the blind x (singular-series sums, four-point HL by sampling) was computed
  before this file was written (blind/hl23..25.txt); it contains no prime data.

## Definitions (integer analog of ronde4 / W4b kappa)

* f(n) = Lambda(n) for odd n <= x, f = 0 otherwise (von Mangoldt, prime powers included, powers of 2 dropped so every
  odd shift is identically zero). Lambda rather than the prime indicator because then the HL density is exactly 1, the
  four-point volumes are exact lattice counts, and the sum rule cancels the x log x terms (see below).
* R(h) = sum_{n} f(n) f(n+h) (both n, n+h <= x), h even, 2 <= h < x: ALL shifts of the space (regime (i)); exact by one
  real FFT of length x (odd subsequence). Check: sum_h R(h) = (psi_odd^2 - sum f^2)/2 to rounding.
* HL main term: S(h) (x - h), S(h) = 2 C2 prod_{p | h, p > 2} (p-1)/(p-2). E(h) = R(h) - S(h)(x-h).
* D = diag = sum_{h even > 0} sum_n f(n)^2 f(n+h)^2 = ((sum f^2)^2 - sum f^4)/2 (exact; the Poisson/diagonal size).
* kappa(x) = sum_{h even} E(h)^2 / D.  (Poisson-like errors would give kappa = 1.)
* Exact decomposition: sum R^2 = D + 2 N3 + Q4, with 2 N3 the three-term-AP configurations (d = +-h) and Q4 the
  four-distinct-point configurations {n, n+h, n+d, n+d+h}; kappa = 1 + 2N3/D + (Q4 - sum S^2 w^2 - 2X)/D,
  X = sum_h S(h)(x-h) E(h) (the S-weighted sum rule, the analog of ksr / BDH-Hooley).

## Model Z_int (frozen)

    kappa_Z(x) = 1 + T3 + T4 + c W1/D,  c = 3

* T3 = 2 N3_HL / D: three-point HL, N3_HL = sum_{h even, 3|h} S3(h) sum_{h < m <= x-h} log m,
  S3(h) = 9 C3' prod_{p | h, p >= 5} (p-1)/(p-3), C3' = prod_{p>=5} (1-3/p)(1-1/p)^-3 = 0.635166354300828.
* T4 = [sum_{h} sum_{d even, d != 0, +-h, |d| < x-h} S4(h,d)(x-h-|d|) - sum_h S(h)^2 (x-h)^2]/D: the four-point HL
  deficit, S4 the singular series of {0,h,d,d+h} (exact local factors at 2 and 3, C4' = prod_{p>=5}(1-4/p)(1-1/p)^-4
  = 0.307494878464523, correction factors (p-2)/(p-4), (p-3)/(p-4), (p-1)/(p-4) for p dividing h or d, d+h or d-h,
  both). Computed exactly for x <= 2^18 (checked against a direct Python factorization at x = 512 to 3e-7) and by a
  stratified ratio estimator (32 strata in h, full d-sum per sampled h) for larger x; its standard error is reported.
* W1 = sum over the same (h,d) set of S4(h,d) (each tuple counted once, no volume) = 2 sum_h S(h)^2 (x-h) (1 + O(x^-0.9)).
  c W1 is the conjectured per-tuple finite-size excess: every non-degenerate four-point configuration has c = 3 extra
  positions (CONJECTURE C1_int, the integer transfer of W4b's C1 "3/N", read as "3 extra positions per tuple";
  in F_2[t] every tuple has the same number N of positions so "relative 3/N" and "3 positions per tuple" coincide;
  over Z they do not, and training decides the form: see below).
* D in the prediction is the smooth value D_th from sum_{odd n<=x} Lambda^2 = x log x - x - (log 2)^2 floor(log2 x),
  sum Lambda^4 = x(L^3 - 3L^2 + 6L - 6) (training: D/D_th - 1 = -4e-4 at 2^22).
* X (the cross / sum-rule term) is set to its HL value 0, and the zero fluctuation of the linear part (psi(t) - t, and
  L(s,chi) for small moduli: the BDH/Montgomery-Hooley piece, called dev in W4b) is NOT modelled (no zero tables here):
  it is the unmodelled noise of the tolerance.

### How the form was chosen on training (x <= 2^22)

* Pure four-point HL (M0 = 1 + T3 + T4, the analog of k4/B4) undershoots kappa at every training x, by 0.54 (2^10)
  down to 0.072 (2^22).
* The h-profile and the S(h)-class split of that residual at x = 2^16 (per shift, exact): residual / W1 is the same in
  all four classes (3|h, 5|h) (3.34, 3.43, 3.72, 3.67) while residual / diag varies by a factor 2.9. So the excess is
  carried by four-point tuples with S4 weight, one unit per tuple (W1 form), not by a relative 6/x on the volumes
  (literal F2 3/N form: wrong h-profile, coefficient 1.8) and not diagonal-like.
* c_eff = (kappa - M0)/(W1/D): 3.56, 3.39, 3.34, 3.47, 3.15, 2.89, 3.18 at 2^16..2^22 (training mean 3.28). The
  discrete value c = 3 is the registered conjecture; the small-x excess over 3 (+0.012..0.025 at 2^16..2^19) is
  attributed to prime powers (the three-point part shows the same: T3(data) - T3(HL) = (0.71 to 0.75)/sqrt(x) over
  2^10..2^16), size b/sqrt(x) with b ~ 6.5; unmodelled, carried in the tolerance.

## Alternatives registered (reported, secondary)

* M0: pure HL, c = 0 (no parameter).
* MB: c = 3.28098765 (training mean, one fitted constant).
* MC: c = B/log x, B = 42.9804178 (training fit, decaying form).
* MD: residual = A/log^3 x, A = 232.334187 (training fit).

## Tolerance (derived, not guessed)

sigma^2 = sigma_dev^2 + sigma_MC^2 + sigma_pp^2 + sigma_D^2 with
* sigma_dev = 0.0068: rms of the training residual about the one-constant model MB at 2^16..2^22 (contains the
  zero-fluctuation dev, MC error of training and any trend misfit: conservative),
* sigma_MC = standard error of the sampled four-point sum at that x (from the run),
* sigma_pp = 6.5/sqrt(x) (the unmodelled prime-power term, its full size),
* sigma_D = 0.75 x 5e-4 (smooth diagonal error times |kappa - 1|).
Window = Z +- 3 sigma.

## Training table (prime data, x <= 2^22; T3, T4, W1 normalized by the data diagonal)

""")
out.append(tr)
out.append("\n## Predictions (BLIND)\n\n| log2 x | T3 | T4 | W1/D_th | M0 (HL only) | **Z_int (c=3)** | MB | MC | MD | sigma_MC | sigma_pp | sigma | window Z +- 3 sigma |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|\n")
for r in rows:
    out.append(f"| {r['k']} | {r['t3']:.5f} | {r['t4']:.5f} | {r['w1']:.5f} | {r['m0']:.5f} | **{r['ma']:.5f}** | {r['mb']:.5f} | {r['mc']:.5f} | {r['md']:.5f} | {r['smc']:.5f} | {r['spp']:.5f} | {r['s']:.5f} | [{r['ma']-3*r['s']:.5f}, {r['ma']+3*r['s']:.5f}] |\n")
out.append("\n(W1 from 2 sum S^2 (x-h); the independent sampled W1 agrees: " + ", ".join(f"2^{r['k']}: {r['w1e']:.5f}" for r in rows) + ".)\n")
p4lo=[];
sc=[r['s']/r['w1'] for r in rows]
mc=math.sqrt(sum(v*v for v in sc))/3
out.append(f"""
## Verdict rules

* P1 (main): kappa(2^23), kappa(2^24), kappa(2^25) each inside its Z_int window. PASS = all three.
* P2: pure four-point HL fails: kappa - M0 > 3 sigma at all three x (expected: the gap is about 3 W1/D = 0.05-0.06).
* P3: per-tuple coefficient. c_meas(x) = (kappa - M0)/(W1/D_th), mean over the three x must lie in
  3 +- 3 x {mc:.3f} = [{3-3*mc:.3f}, {3+3*mc:.3f}] (sigma of the mean = sqrt(sum (sigma/(W1/D))^2)/3 = {mc:.3f}).
  This excludes c = 0 (pure HL), c = 6 (3 positions per odd position) and c = 12 (F2 full-space count).
* P4 (secondary, no verdict weight): which of Z_int, MB, MC, MD is closest at each x (differences are 0.005-0.01, at or
  below sigma: not expected to discriminate).
* Gates before verdicts: sum_h R(h) equals (psi_odd^2 - sum f^2)/2 to 1e-9 relative; kappa(2^22) recomputed equals
  0.262459914; T3(data) - T3(HL) within 2/sqrt(x).
* Fraction of the HL miss explained: (Z_int - M0)/(kappa - M0), reported per x.
""")
open("PREDICTIONS_x1.md","w").write("".join(out))
print("".join(out))
