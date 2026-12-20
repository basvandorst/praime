"""Ronde 26, idee 1: rechte in de oorspronkelijke puzzelcoordinaten (n, f), n = m^2, f = a = (p+q)/2, reeks gesorteerd op n.
In (ln n, ln f) geldt exact ln f = 1/4 ln n + ln cosh(theta), theta = 1/2 ln(q/p): een strook van hoogte ln cosh(theta_max) boven de rechte y = x/4,
en de ondergrens f = n^(1/4) (theta = 0) is de 'lijn' van de maker (d = f - ceil(n^1/4) = 0 bij 4 van 5 makerrijen).
Maten als in 23.1/24.1: |rho|, PCA-strookbreedte w (dwars/langs), lokale afwijking delta = |residu|/||P|| (mediaan, max; assen op mediaan geschaald)."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import semipriemen, band, RIJEN_M
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
S = semipriemen(300000)          # (m, p, q), gesorteerd op m (= op n)
L = math.log
def lokaal(pts):
    n = len(pts); X = [float(p[0]) for p in pts]; Y = [float(p[1]) for p in pts]
    sX = sorted(abs(x) for x in X)[n//2] or 1.0; sY = sorted(abs(y) for y in Y)[n//2] or 1.0
    X = [x/sX for x in X]; Y = [y/sY for y in Y]
    mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); syy = sum((y-my)**2 for y in Y); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    s = sxy/sxx; c = my - s*mx; nrm = math.sqrt(1 + s*s)
    r = [(y - s*x - c)/nrm for x, y in zip(X, Y)]
    d = sorted(abs(ri)/math.hypot(x, y) for ri, x, y in zip(r, X, Y))
    return dict(med=d[n//2], max=d[-1], slope=s*sY/sX)
ASSEN = [("(n, f)",                lambda m,p,q: (m*m, (p+q)//2)),
         ("(sqrt n, f) = (m, a)",  lambda m,p,q: (m, (p+q)//2)),
         ("(n^1/4, f)",            lambda m,p,q: (math.sqrt(m), (p+q)//2)),
         ("(ln n, ln f)",          lambda m,p,q: (2*L(m), L((p+q)/2))),
         ("(ln n, ln(f - n^1/4))", lambda m,p,q: (2*L(m), L((p+q)/2 - math.sqrt(m))))]
pr("# Ronde 26 idee 1: de puzzelreeks (n_k, f_k) op volgorde van n in vijf as-paren; |rho|, PCA-breedte w, lokale delta (mediaan, max), helling van de kleinste-kwadratenrechte.")
pr("# Theorie: (ln n, ln f): y = x/4 + ln cosh theta, strook [0, ln cosh theta_max] boven de rechte; (ln n, ln(f - n^1/4)): y = x/4 + ln(cosh theta - 1), onbegrensd naar beneden bij theta -> 0.")
sets = [("eerste 100", S[:100]), ("eerste 1000", S[:1000]), ("alle <= 3e5", S), ("7 puzzelrijen", [t for t in S if t[0] in RIJEN_M])]
pr(f"\n{'reeks':<16}{'N':>7} | {'as-paar':<24}{'|rho|':>9}{'w':>10}{'delta_med':>11}{'delta_max':>11}{'helling':>10}")
for naam, V in sets:
    for an, f in ASSEN:
        pts = [f(*t) for t in V]
        w, rho = band(pts); lk = lokaal(pts)
        pr(f"{naam:<16}{len(V):>7} | {an:<24}{rho:>9.5f}{w:>10.4f}{lk['med']:>11.4f}{lk['max']:>11.4f}{lk['slope']:>10.4f}")
# strook in (ln n, ln f): hoogte boven y = x/4 is ln cosh theta
pr("\nStrook in (ln n, ln f): hoogte h = ln f - 1/4 ln n = ln cosh theta (exact, 0 fouten gecontroleerd); verdeling van h / h_max per reeks (theta_max = 1/2 ln(q_max/3)):")
for naam, V in sets[:3]:
    H = sorted(L((p+q)/2) - 0.5*L(m) for m,p,q in V)
    chk = max(abs(h - L(math.cosh(0.5*L(q/p)))) for h,(m,p,q) in zip([L((p+q)/2) - 0.5*L(m) for m,p,q in V], V))
    hmax = max(H); n = len(H)
    qs = [H[int(n*f)]/hmax for f in (0.1, 0.25, 0.5, 0.75, 0.9)]
    frac_d0 = sum(1 for m,p,q in V if (p+q)//2 == math.isqrt(m) + (0 if math.isqrt(m)**2 == m else 1)) / n
    frac_low = sum(1 for h in H if h < 0.1*hmax) / n
    pr(f"  {naam:<14}: h_max = {hmax:.3f} (theta_max {max(0.5*L(q/p) for m,p,q in V):.3f}), controle |h - ln cosh theta| <= {chk:.1e}; kwantielen h/h_max 10/25/50/75/90 % = {', '.join(f'{x:.2f}' for x in qs)}; "
       f"aandeel h < 0,1 h_max: {frac_low:.1%}; aandeel op de onderlijn d = 0 (f = ceil(n^1/4)): {frac_d0:.2%}")
# maker: d = 0 bij 4 van 5 makerrijen
pr("\nMakerlijn f = n^1/4: d = f - ceil(n^1/4) per puzzelrij:")
for m,p,q in [t for t in S if t[0] in RIJEN_M]:
    a = (p+q)//2; c = math.isqrt(m) + (0 if math.isqrt(m)**2 == m else 1)
    pr(f"  n = {m*m:>6}  f = {a:>3}  ceil(n^1/4) = {c:>3}  d = {a-c}  h/h_max(klasse) = {(L(a) - 0.5*L(m)):.3f}  theta = {0.5*L(q/p):.3f}")
# kans dat 4 van 5 willekeurige semipriemen in het makerbereik d = 0 hebben
V = [t for t in S if t[0] <= 91]
k0 = sum(1 for m,p,q in V if (p+q)//2 == math.isqrt(m) + (0 if math.isqrt(m)**2 == m else 1))
pr(f"\nOnder de {len(V)} oneven semipriemen m <= 91 hebben {k0} d = 0 ({k0/len(V):.0%}); de maker koos 4 van 5 met d = 0 (hypergeometrisch: zie 17.10, 'maker koos uit de 5 % makkelijkste' geldt pas bij grote m; hier is d = 0 nog gewoon).")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r26_01.txt', 'w').write('\n'.join(out) + '\n')
