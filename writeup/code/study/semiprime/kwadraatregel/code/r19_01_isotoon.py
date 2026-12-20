"""Ronde 19, idee 1: optimum over alle monotone as-transformaties (b -> phi(b), a -> psi(a)).
Deel A: machtsfamilie (b^alpha, a^beta) met strookmaten en randrechtheid.
Deel B: vrije monotone phi, psi via alternerende isotone regressie (ACE) -> maximale correlatie.
Deel C: zelfde transformatie op beide assen (phi = psi), stuksgewijs lineair, coordinaat-opstijging."""
import sys, math, time, json
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time()
D = veld(); S = semipriemen(300000)
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

def randen(pts, nb=20):
    """Randrechtheid in PCA-frame: per u-bak min/max van v. Geeft (rms-afwijking onderrand van rechte / gem. breedte,
    idem bovenrand, (helling_boven - helling_onder)*L / gem. breedte): alles 0 = twee rechte evenwijdige randen."""
    n = len(pts); mx = sum(p[0] for p in pts)/n; my = sum(p[1] for p in pts)/n
    sxx = sum((p[0]-mx)**2 for p in pts); syy = sum((p[1]-my)**2 for p in pts); sxy = sum((p[0]-mx)*(p[1]-my) for p in pts)
    th = 0.5*math.atan2(2*sxy, sxx-syy); c, s = math.cos(th), math.sin(th)
    uv = sorted(((p[0]-mx)*c+(p[1]-my)*s, -(p[0]-mx)*s+(p[1]-my)*c) for p in pts)
    k = max(1, n//nb); U=[]; LO=[]; HI=[]
    for i in range(0, n - k + 1, k):
        blk = uv[i:i+k]; U.append(sum(u for u,_ in blk)/len(blk)); LO.append(min(v for _,v in blk)); HI.append(max(v for _,v in blk))
    W = [h-l for h,l in zip(HI,LO)]; mw = sum(W)/len(W); L = max(U)-min(U)
    def fit(Y):
        mu = sum(U)/len(U); my_ = sum(Y)/len(Y); sl = sum((u-mu)*(y-my_) for u,y in zip(U,Y))/sum((u-mu)**2 for u in U)
        ic = my_ - sl*mu; rms = math.sqrt(sum((y-ic-sl*u)**2 for u,y in zip(U,Y))/len(U)); return sl, rms
    sl_lo, rms_lo = fit(LO); sl_hi, rms_hi = fit(HI)
    return rms_lo/mw, rms_hi/mw, (sl_hi-sl_lo)*L/mw

def mk(sub, al, be):
    return [(b**al, a**be) for a, b in sub]

pr("=== Deel A: machtsfamilie (b^alpha, a^beta); w = relatieve strookbreedte (dwars/langs), rho = |correlatie|")
pr("    randen: kromming = rms-afwijking van de rand t.o.v. een rechte, gedeeld door de gemiddelde strookbreedte (0 = rechte rand);")
pr("    niet-evenwijdigheid = (helling boven - helling onder) * lengte / gemiddelde breedte (0 = evenwijdig; +: strook wordt breder)")
pr("    Exact: in (b^al, a^al) zijn de randen y = (x^(2/al) + m_min)^(al/2) en idem m_max: recht en evenwijdig alleen bij al = 2 (y = x + m);")
pr("    verwachte breedte bij al = 2 voor de eerste N op m: w = (M - 15)/(2 a_max^2) ~ 18/M (a_max ~ M/6, kolom p = 3).")
sets = {'veld eerste 100 (op m)': [(r[0], r[1]) for r in sorted(D, key=lambda r: r[2])[:101]],
        'veld alle 13861': [(r[0], r[1]) for r in D],
        'semipriemen eerste 1000': [((p+q)//2, (q-p)//2) for m,p,q in S[:1001]],
        'semipriemen eerste 10000': [((p+q)//2, (q-p)//2) for m,p,q in S[:10001]],
        'puzzelrijen (7)': [((p+q)//2, (q-p)//2) for m,p,q in S if m in RIJEN_M]}
for naam, sub in sets.items():
    M = max(a*a-b*b for a,b in sub); am = max(a for a,b in sub)
    pr(f"-- {naam}: N={len(sub)}, M={M}, a_max={am}, 18/M={18/M:.5f}, (M-15)/(2 a_max^2)={(M-15)/(2*am*am):.5f}")
    for al, be in [(1,1),(1.5,1.5),(2,2),(2.5,2.5),(3,3),(4,4),(6,6),(2,1),(1,2),(2,3),(3,2),(0.5,0.5)]:
        pts = mk(sub, al, be); w, r = band(pts)
        if len(sub) >= 40: rl, rh, cw = randen(pts); extra = f"  randen: kromming onder/boven {rl:.3f}/{rh:.3f}, niet-evenwijdigheid {cw:+.2f}"
        else: extra = ''
        pr(f"   alpha={al:<4} beta={be:<4}  w={w:.5f}  rho={r:.6f}{extra}")

pr("\n=== Deel B: vrije monotone phi(b), psi(a) via alternerende isotone regressie (ACE, Breiman-Friedman 1985: bekende techniek)")
def ace(sub, iters=60):
    A = [a for a,b in sub]; B = [b for a,b in sub]
    psi = {a: float(a) for a in set(A)}
    for it in range(iters):
        # phi(b) = E[psi(a) | b], isotoon in b
        grp = {}
        for a, b in sub: grp.setdefault(b, []).append(psi[a])
        xs = sorted(grp); phi = pava(xs, [sum(grp[x])/len(grp[x]) for x in xs], [len(grp[x]) for x in xs])
        # normaliseer
        vals = [phi[b] for b in B]; mu = sum(vals)/len(vals); sd = math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
        phi = {k: (v-mu)/sd for k, v in phi.items()}
        grp = {}
        for a, b in sub: grp.setdefault(a, []).append(phi[b])
        xs = sorted(grp); psi = pava(xs, [sum(grp[x])/len(grp[x]) for x in xs], [len(grp[x]) for x in xs])
        vals = [psi[a] for a in A]; mu = sum(vals)/len(vals); sd = math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
        psi = {k: (v-mu)/sd for k, v in psi.items()}
    X = [phi[b] for b in B]; Y = [psi[a] for a in A]
    return phi, psi, corr(X, Y), band(list(zip(X, Y)))
def exponent(f):
    """log-log helling van f (verschoven naar positief) tegen argument, alleen argument >= 2."""
    ks = sorted(k for k in f if k >= 2); mn = min(f.values())
    xs = [math.log(k) for k in ks]; ys = [math.log(f[k]-mn+1e-9) for k in ks]
    return corr(xs, ys) and (sum((x-sum(xs)/len(xs))*(y-sum(ys)/len(ys)) for x,y in zip(xs,ys)) / sum((x-sum(xs)/len(xs))**2 for x in xs))
for naam in ['veld eerste 100 (op m)', 'semipriemen eerste 1000', 'veld alle 13861', 'semipriemen eerste 10000']:
    sub = sets[naam]; nA = len(set(a for a,b in sub)); nB = len(set(b for a,b in sub))
    phi, psi, r, (w, _) = ace(sub)
    # vorm: welk aandeel van de variantie zit in de bovenste 5 % van de waarden? en effectief aantal niveaus
    def eff(f, keys):
        vals = sorted(set(round(f[k], 9) for k in keys)); return len(vals)
    A = [a for a,b in sub]; B = [b for a,b in sub]
    pr(f"-- {naam}: N={len(sub)}, distincte a={nA}, distincte b={nB}  ->  ACE rho={r:.6f}  w={w:.5f}  niveaus psi={eff(psi,A)} phi={eff(phi,B)}  "
       f"vgl. (b,a) rho={band(sub)[1]:.6f}, (b^2,a^2) rho={band(mk(sub,2,2))[1]:.6f}")
    # fit exponent van psi en phi (log-log) op middenstuk
    ks = sorted(psi); ks = ks[len(ks)//10: 9*len(ks)//10]; mn = min(psi.values())
    xs = [math.log(k) for k in ks]; ys = [math.log(psi[k]-mn+1e-12) for k in ks]
    mx_, my_ = sum(xs)/len(xs), sum(ys)/len(ys); ex_psi = sum((x-mx_)*(y-my_) for x,y in zip(xs,ys))/sum((x-mx_)**2 for x in xs)
    kb = sorted(k for k in phi if k >= 2); kb = kb[len(kb)//10: 9*len(kb)//10]; mnb = min(phi.values())
    xs = [math.log(k) for k in kb]; ys = [math.log(phi[k]-mnb+1e-12) for k in kb]
    mx_, my_ = sum(xs)/len(xs), sum(ys)/len(ys); ex_phi = sum((x-mx_)*(y-my_) for x,y in zip(xs,ys))/sum((x-mx_)**2 for x in xs)
    pr(f"     vorm: psi(a) ~ a^{ex_psi:.2f} (log-log middenstuk), phi(b) ~ b^{ex_phi:.2f}; psi op a=10,100,{max(psi)}: {psi.get(10, float('nan')):.3f} "
       f"{psi.get(100, float('nan')) if 100 in psi else float('nan'):.3f} {psi[max(psi)]:.3f}; phi op b=1,10,{max(phi)}: {phi.get(1,float('nan')):.3f} {phi.get(10,float('nan')):.3f} {phi[max(phi)]:.3f}")

pr("\n=== Deel C: zelfde monotone transformatie op beide assen (phi = psi), stuksgewijs lineair in log(x), 30 knopen, coordinaat-opstijging op corr(phi(a), phi(b))")
def same_transform(sub, K=30, sweeps=12):
    A = [a for a,b in sub]; B = [b for a,b in sub]; lo = min(B); hi = max(A)
    L0, L1 = math.log(lo), math.log(hi); knots = [math.exp(L0 + (L1-L0)*i/K) for i in range(K+1)]
    inc = [1.0]*K   # increments >= 0
    def phi_of(x, inc):
        lx = math.log(x); pos = (lx - L0)/(L1-L0)*K; i = min(int(pos), K-1); fr = pos - i
        return sum(inc[:i]) + inc[i]*fr
    def score(inc):
        cum = [0.0]
        for v in inc: cum.append(cum[-1]+v)
        def f(x):
            lx = math.log(x); pos = (lx-L0)/(L1-L0)*K; i = min(int(pos), K-1); fr = pos-i
            return cum[i] + inc[i]*fr
        return corr([f(a) for a in A], [f(b) for b in B]), f
    best, f = score(inc)
    for sw in range(sweeps):
        improved = False
        for i in range(K):
            for fac in (4.0, 0.25, 2.0, 0.5, 1.5, 0.67):
                trial = inc[:]; trial[i] *= fac
                sc, ff = score(trial)
                if sc > best + 1e-9: best, inc, f, improved = sc, trial, ff, True
        if not improved: break
    return best, inc, f, knots
for naam in ['semipriemen eerste 1000', 'veld alle 13861']:
    sub = sets[naam]
    r0 = band(sub)[1]; r2_ = band(mk(sub,2,2))[1]
    best, inc, f, knots = same_transform(sub)
    pts = [(f(b), f(a)) for a,b in sub]; w, r = band(pts)
    # lokale exponent d log phi / d log x per knoopinterval
    cum=[0.0]
    for v in inc: cum.append(cum[-1]+v)
    exps = []
    for i in range(3, len(knots)-1):
        if cum[i] > 0 and cum[i+1] > cum[i]: exps.append(math.log(cum[i+1]/cum[i]) / math.log(knots[i+1]/knots[i]))
    pr(f"-- {naam}: (b,a) rho={r0:.6f}, (b^2,a^2) rho={r2_:.6f}, beste gemeenschappelijke phi: rho={best:.6f} w={w:.5f}; "
       f"lokale exponent d ln phi/d ln x per interval: min {min(exps):.2f} mediaan {sorted(exps)[len(exps)//2]:.2f} max {max(exps):.2f}; "
       f"phi-toenames (genormeerd): {' '.join(f'{v/sum(inc):.3f}' for v in inc)}")
pr(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r19_01.txt', 'w').write('\n'.join(out) + '\n')
