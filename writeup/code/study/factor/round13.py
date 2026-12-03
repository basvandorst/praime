"""
Round 13: a family/second-moment preparation -- can anything beat single-character B^(-1/2)
for the FIXED character chi_{-N}, giving theta>1/2 for the Shanks/class-number leg?

Exact ground truth (Dirichlet class number formula, D<0): L(1,chi_D) = 2*pi*h(D)/(w*sqrt|D|), w=2 for |D|>4.
So truncation error of any estimator is measured to machine precision. theta_est defined by
    rel_error(B) = |est_B - L| / L  ~  B^(-theta_est).
Single Euler truncation => theta=1/2 (GRH square-root cancellation). theta>1/2 for some cheap estimator
built from <=B primes would give a Shanks preparation with theta>1/2 -> factoring exponent 1/(4+2theta) < 1/5.

Estimators from the SAME B primes (cost X ~ pi(B)):
  (1) single   : P(B) = prod_{p<=B} (1 - chi(p)/p)^(-1)                      [the standard leg]
  (2) cesaro   : running Cesaro mean of P(B') over B'<=B (smooths the sqrt-cancellation oscillation)
  (3) richards : Richardson-type pairing P(B) + (P(B)-P(B/2)) to cancel the leading B^(-1/2) oscillation
  (4) moment2  : second-moment/family combiner -- geometric mean of P over a small family of TWISTS
                 chi_D * (Kronecker twist by tiny fundamental d), which all share the zeros of L(.,chi_D)?
                 (test whether a twist-family average converges faster for chi_D itself; expected: NO, twists
                  are DIFFERENT L-functions, their average does not pin chi_D).

PRE-REGISTERED PREDICTIONS:
 P13-1 single theta = 0.50 +- 0.07 (GRH sqrt-cancellation), no trend.
 P13-2 cesaro/richardson lower the CONSTANT and may add a log factor but theta stays <= 0.5 + 0.05
       (acceleration cannot beat sqrt-cancellation of a single L at s=1 by an exponent).
 P13-3 moment2 (twist family) does NOT converge to L(.,chi_D) faster -- it targets the wrong number;
       its theta measured against L(chi_D) is <= 0 (bias) or ~0.5 at best. Family avg is ORTHOGONAL to pinning chi_D.
 P13-4 ESCALATE only if some estimator shows theta >= 0.60 with a rising local slope AND converges to L(chi_D).
 Expected honest verdict: theta=1/2 for every factor-pinning estimator -> no theta>1/2 Shanks preparation.
"""
import math, random, statistics
from sympy import primerange, jacobi_symbol
import cypari2
pari = cypari2.Pari()

def fundamental_disc_neg(N):
    # D<0 fundamental: -N if N%4==3 else -4N  (N squarefree-ish; fine for semiprimes)
    return -N if N % 4 == 3 else -4*N

def L_exact(D):
    # L(1,chi_D) = 2*pi*h/(w*sqrt|D|),  w=2 for |D|>4
    h = int(pari.qfbclassno(D))
    w = 2
    return 2*math.pi*h/(w*math.sqrt(abs(D))), h

def chi(D, p):
    return int(jacobi_symbol(D % p, p)) if p != 2 else (0 if D % 2 == 0 else (1 if D % 8 in (1,7) else -1))

def partial_products(D, primes):
    """return list of (pi_count, P) cumulative Euler product over the given prime list."""
    P = 1.0; out = []
    for i, p in enumerate(primes, start=1):
        c = chi(D, p)
        if c != 0:
            P *= 1.0/(1.0 - c/p)
        out.append((i, P))
    return out

def fit_theta(pairs):
    # pairs: (X, relerr); fit log relerr ~ -theta log X ; also local slope
    pts = [(x, e) for x, e in pairs if e > 0]
    if len(pts) < 3: return float('nan'), float('nan')
    xs = [math.log(x) for x, _ in pts]; ys = [math.log(e) for _, e in pts]
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    num = sum((xs[i]-mx)*(ys[i]-my) for i in range(n)); den = sum((xs[i]-mx)**2 for i in range(n))
    slope = num/den
    local = (ys[-1]-ys[-2])/(xs[-1]-xs[-2])
    return -slope, -local

def run(N, label, Bmax=2*10**6):
    D = fundamental_disc_neg(N)
    L, h = L_exact(D)
    primes = list(primerange(2, Bmax+1))
    pp = partial_products(D, primes)
    # checkpoints log-spaced in pi-count
    npr = len(pp)
    cps = sorted(set(int(npr**(j/12)) for j in range(4, 13)) | {npr})
    cps = [c for c in cps if 2 <= c <= npr]
    Pvals = {c: pp[c-1][1] for c in cps}
    # (1) single
    single = [(c, abs(Pvals[c]-L)/L) for c in cps]
    # (2) cesaro: mean of P over all partials up to c
    cum = 0.0; means = []
    for i,(cnt,P) in enumerate(pp, start=1):
        cum += P; means.append(cum/i)
    cesaro = [(c, abs(means[c-1]-L)/L) for c in cps]
    # (3) richardson: 2*P(c) - P(c/2)  (cancel leading oscillation term)
    rich = []
    for c in cps:
        c2 = max(1, c//2)
        est = 2*pp[c-1][1] - pp[c2-1][1]
        rich.append((c, abs(est-L)/L))
    # (4) moment2: geometric mean of P over a tiny family of real twists D*d0 (d0 in small fundamental set)
    #     all evaluated with the SAME primes; test convergence TO L(chi_D).
    twistds = [1, -3, 5, -7]   # include d0=1 (chi_D itself); others are different characters
    fam_pp = []
    for d0 in twistds:
        Dt = D if d0==1 else D*d0
        fam_pp.append(partial_products(Dt, primes))
    moment2 = []
    for c in cps:
        vals = [fp[c-1][1] for fp in fam_pp]
        gm = math.copysign(abs(math.prod(vals))**(1/len(vals)), 1)  # geometric mean (all >0 typically)
        moment2.append((c, abs(gm-L)/L))
    print(f"\n{label}  N={N}  D={D}  h={h}  L(1,chi_D)={L:.6f}  (pi(Bmax)={npr})")
    for name, series in [("single",single),("cesaro",cesaro),("richardson",rich),("moment2-twistfam",moment2)]:
        th, loc = fit_theta(series)
        tail = series[-1][1]
        print(f"  {name:16s} theta={th:5.3f}  local={loc:5.3f}  relerr(Bmax)={tail:.3e}")
    return single, cesaro, rich, moment2

if __name__ == "__main__":
    rr = random.Random(2026)
    from sympy import isprime
    def rp(bits):
        while True:
            x = rr.getrandbits(bits)|(1<<(bits-1))|1
            if isprime(x): return x
    # a few factoring-relevant semiprimes (D=-N or -4N), sizes 40-56 bit (h computable fast & exact)
    Ns = [860510113795463]                      # challenge (50-bit)
    Ns += [rp(20)*rp(20) for _ in range(2)]     # ~40-bit
    Ns += [rp(24)*rp(24) for _ in range(2)]     # ~48-bit
    allth = {k: [] for k in ("single","cesaro","richardson","moment2")}
    for i, N in enumerate(Ns):
        s,c,r,m = run(N, f"semiprime[{i}]")
        for name, series in zip(("single","cesaro","richardson","moment2"), (s,c,r,m)):
            th,_ = fit_theta(series);
            if th==th: allth[name].append(th)
    print("\n=== theta across the ensemble (factor-pinning estimators of L(1,chi_{-N})) ===")
    for name in ("single","cesaro","richardson","moment2"):
        v=allth[name]
        print(f"  {name:12s} mean theta = {statistics.mean(v):.3f} +- {statistics.pstdev(v):.3f}   (n={len(v)})")
    print("\nGATE: any estimator with mean theta>=0.60 that CONVERGES to L(chi_D) => escalate (theta>1/2 Shanks prep).")
