"""Idee 5: wet van de moeilijkheid r = f/n^(1/4) = cosh(theta), theta = (1/2)(1-2u) ln m, u = ln p/ln m met dichtheid 1/(u(1-u));
toets op semipriemen; de maker als statistische bron."""
import math, sys, time, random, bisect
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import zeef, RIJEN, rijen_pqfb

t0 = time.time()
X = 10**6
s = zeef(X); P = [i for i in range(3, X+1) if s[i]]

def wet_cdf(R, m):
    """P(r <= R | m) onder de wet, p oneven priem >= 3, p<q."""
    L = math.log(m); u0 = math.log(3)/L
    if R <= 1: return 0.0
    th = math.acosh(R); u = 0.5 - th/L
    if u <= u0: return 1.0
    G = lambda v: math.log(v*(1-u0)/((1-v)*u0))
    return 1 - G(u)/G(0.5)

# empirisch in band X/2 < pq <= X
rs = []
for i, p in enumerate(P):
    if p*p > X: break
    lo = bisect.bisect_right(P, (X//2)//p); hi = bisect.bisect_right(P, X//p)
    for q in P[max(lo, i+1):hi]:
        rs.append(((p+q)/2)/math.sqrt(p*q))
rs.sort(); n = len(rs)
m_mid = 0.75*X
ks = max(abs((k+1)/n - wet_cdf(r, m_mid)) for k, r in enumerate(rs[::7]))  # grove KS op deelsteekproef
ks = max(abs(bisect.bisect_right(rs, R)/n - wet_cdf(R, m_mid)) for R in [1+0.0005*j for j in range(1, 200)] + [1.1+0.05*j for j in range(1, 60)] + [5, 10, 20, 50, 100, 200])
print(f"semipriemen in ({X//2}, {X}]: {n}; KS-afstand empirische verdeling van r versus de wet: {ks:.3f}")
for R in (1.001, 1.01, 1.1, 1.5, 2, 5, 20, 100):
    print(f"  P(r<={R:>6}): empirisch {bisect.bisect_right(rs, R)/n:.4f}, wet {wet_cdf(R, m_mid):.4f}")
med_emp = rs[n//2]; print(f"  mediaan r empirisch {med_emp:.2f}; wet: {next(R for R in [1+0.01*j for j in range(1, 100000)] if wet_cdf(R, m_mid) >= 0.5):.2f}")

# de maker
print("\nDe maker: percentiel van elke rij onder de wet (bij de eigen m), en P(d=0|m) = P(r < 1 + 1/sqrt m):")
pct = []
for n_, p, q, f, b in rijen_pqfb():
    m = p*q; r = f/math.sqrt(m); u = wet_cdf(r, m); pct.append(u)
    print(f"  n={n_:6d} m={m:3d} r={r:.3f} percentiel {100*u:5.1f}%   P(d=0|m)={wet_cdf(1+1/math.sqrt(m), m):.3f}  (d={f - math.ceil(math.sqrt(m)-1e-9)})")
fisher = -2*sum(math.log(u) for u in pct)
# chi2 cdf met 14 vrijheidsgraden: overlevingskans = e^{-x/2} sum_{k<7} (x/2)^k/k!
surv = math.exp(-fisher/2)*sum((fisher/2)**k/math.factorial(k) for k in range(7))
print(f"  alle 7 onder de mediaan: kans 2^-7 = {2**-7:.4f}; Fisher-combinatie van de percentielen: chi2={fisher:.1f} (14 vg), p = {surv:.2e}")
print(f"  P(d=0|m) voor m=10^4: {wet_cdf(1+0.01, 1e4):.3f}, m=10^6: {wet_cdf(1+0.001, 1e6):.3f}, m=10^15: {wet_cdf(1+10**-7.5, 1e15):.4f}; de maker haalde 5/7.")

# monotonie-toets: 7 rijen uit alle (pq)^2 met 15<=pq<=209, gesorteerd op n: kans dat f stijgt
Pk = [p for p in P if p <= 70]
rows = [(p*q, (p+q)//2) for i, p in enumerate(Pk) for q in Pk[i+1:] if p*q <= 209]
random.seed(7); M = 200000; mono = 0; mono_low = 0; low_cnt = 0
rows_r = [(m, f, f/math.sqrt(m)) for m, f in rows]
for _ in range(M):
    sel = sorted(random.sample(rows, 7))
    fs = [f for m, f in sel]
    if all(a < b for a, b in zip(fs, fs[1:])): mono += 1
print(f"\nMonotonie: onder {len(rows)} mogelijke rijen met pq<=209 is de kans dat 7 willekeurige rijen, gesorteerd op n, ook in f stijgen: {mono/M:.4f}")
# gezamenlijk, maar nu EMPIRISCH binnen de 36 rijen (de wet is asymptotisch en zegt niets bij m=15..39):
rr = sorted(f/math.sqrt(m) for m, f in rows); med = rr[len(rr)//2]
rang = {m: sum(1 for x in rr if x < f/math.sqrt(m)) + 1 for m, f in rows}
puz = [(p*q, (p+q)//2) for n_, p, q, f, b in rijen_pqfb()]
print(f"  empirische rangen van de 7 puzzelrijen onder de {len(rows)} rijen met pq<=209 (1 = kleinste spreiding): {[rang[m] for m, f in puz]}; mediaanrang {len(rows)/2:.0f}")
onder = sum(1 for m, f in puz if f/math.sqrt(m) < med)
h = len(rows)//2
hyper = (math.comb(h, 7) + math.comb(h, 6)*math.comb(len(rows)-h, 1))/math.comb(len(rows), 7)
cnt = both = 0
for _ in range(M):
    sel = sorted(random.sample(rows, 7))
    if sum(1 for m, f in sel if f/math.sqrt(m) < med) >= 6:
        cnt += 1
        fs = [f for m, f in sel]
        if all(a < b for a, b in zip(fs, fs[1:])): both += 1
print(f"  puzzelrijen onder de empirische mediaan: {onder}/7; kans dat >=6 van 7 willekeurige rijen onder de mediaan liggen: {cnt/M:.4f} (exact hypergeometrisch {hyper:.4f}); én monotoon in f: {both/M:.5f}")
print(f"  -> 'de maker kiest kleine spreiding en een stijgende tabel' heeft onder toeval kans ~{both/M:.0e}; de asymptotische wet alleen (Fisher) kan dat bij zulke kleine m niet zien (p=0.8).")
print(f"tijd {time.time()-t0:.1f}s")
