"""Ronde 27, idee 2: profiel van de strook h = ln f - 1/4 ln n = ln cosh theta boven de makerlijn, per m-decade, alle oneven semipriemen <= 3e5;
percentielen, aandeel onder de d = 0-grens, percentiel van de 7 puzzelrijen, schaalwet van de mediaanhoogte."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import semipriemen, RIJEN_M
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
L = math.log
S = semipriemen(300000)
def h_of(m, p, q): return L((p+q)/2) - 0.5*L(m)
def d0(m, p, q):
    a = (p+q)//2; c = math.isqrt(m) + (0 if math.isqrt(m)**2 == m else 1); return a == c
pr("# Ronde 27 idee 2: hoogte h = ln cosh theta boven de lijn ln f = 1/4 ln n, per decade van m (alle oneven semipriemen <= 3e5)")
pr("# d = 0 <=> f = ceil(sqrt m) <=> h < ln(ceil(sqrt m)/sqrt m) <= ln(1 + 1/sqrt m): de 'onderlijn' van de maker")
pr(f"\n{'decade':<16}{'N':>7}{'h_max':>8}{'p10':>8}{'p25':>8}{'med':>8}{'p75':>8}{'p90':>8}{'d=0':>8}{'h<ln(1+1/sqrt m)':>18}{'theta_med':>10}")
dec = {}
for m, p, q in S:
    k = int(L(m)/L(10)); dec.setdefault(k, []).append((m, p, q))
meds = []
for k in sorted(dec):
    V = dec[k]; H = sorted(h_of(*t) for t in V); n = len(H)
    q_ = lambda f: H[min(n-1, int(n*f))]
    nd0 = sum(d0(*t) for t in V); nlow = sum(h_of(*t) < L(1 + 1/math.sqrt(t[0])) for t in V)
    thmed = sorted(0.5*L(q/p) for m, p, q in V)[n//2]
    gm = math.exp(sum(L(t[0]) for t in V)/n)
    meds.append((gm, q_(0.5), q_(0.25), q_(0.75)))
    pr(f"{f'10^{k}-10^{k+1}':<16}{n:>7}{H[-1]:>8.3f}{q_(0.1):>8.3f}{q_(0.25):>8.3f}{q_(0.5):>8.3f}{q_(0.75):>8.3f}{q_(0.9):>8.3f}{nd0/n:>8.2%}{nlow/n:>18.2%}{thmed:>10.3f}")
# schaalwet mediaan: h_med vs ln m
xs = [L(g) for g, m50, m25, m75 in meds]; ys = [m50 for g, m50, m25, m75 in meds]
n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
sl = sum((x-mx)*(y-my) for x, y in zip(xs, ys))/sum((x-mx)**2 for x in xs); ic = my - sl*mx
pr(f"\nSchaalwet mediaanhoogte: h_med ~ {sl:.4f} ln m + {ic:.3f} (lineair in ln m, R uit {n} decades); vgl. 18.10: mediaan theta 1,69/2,41/3,13 bij M = 10^3/10^4/10^5 -> h = ln cosh theta ~ theta - ln 2")
pr("  interpretatie: h_med = ln cosh(theta_med) en theta_med ~ 1/2 ln(m/p_med^2) met p_med de mediane kleinste priem; de strook wordt in absolute zin breder (~ 1/2 ln m), relatief t.o.v. de lijnhoogte 1/4 ln n = 1/2 ln m blijft h/(1/2 ln m) ~ constant:")
for (g, m50, m25, m75) in meds:
    pr(f"    m ~ {g:9.0f}: h_med/(0,5 ln m) = {m50/(0.5*L(g)):.3f}, kwartielen h/(0,5 ln m) = {m25/(0.5*L(g)):.3f} .. {m75/(0.5*L(g)):.3f}")
# puzzelrijen: percentiel binnen eigen decade en binnen m <= 300
pr("\n7 puzzelrijen: h, d, percentiel van h binnen de eigen decade en binnen alle m <= 2*m_rij:")
for m, p, q in [t for t in S if t[0] in RIJEN_M]:
    h = h_of(m, p, q); k = int(L(m)/L(10)); V = dec[k]
    pc = sum(h_of(*t) <= h for t in V)/len(V)
    W = [t for t in S if t[0] <= 2*m]; pc2 = sum(h_of(*t) <= h for t in W)/len(W)
    a = (p+q)//2; c = math.isqrt(m) + (0 if math.isqrt(m)**2 == m else 1)
    pr(f"  m = {m:>4} = {p}*{q}: h = {h:.4f}, d = {a-c}, percentiel in decade 10^{k}: {pc:.1%}, in m <= {2*m}: {pc2:.1%}")
hs = sorted(h_of(*t) for t in S if t[0] in RIJEN_M)
pr(f"  alle 7 liggen onder h = {hs[-1]:.3f}; aandeel van alle semipriemen <= 3e5 met h <= {hs[-1]:.3f}: {sum(h_of(*t) <= hs[-1] for t in S)/len(S):.2%}; onder h <= {hs[4]:.3f} (5 makerrijen): {sum(h_of(*t) <= hs[4] for t in S)/len(S):.2%}")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r27_02.txt', 'w').write('\n'.join(out) + '\n')
