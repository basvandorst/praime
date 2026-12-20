"""Ronde 19, idee 7: verwachte kosten per methode voor een willekeurige 30-cijferige semipriem (m = √n ∈ [10^15, 2·10^15]),
gewogen met de half-discrete θ-verdeling (ronde 18.10: per kleinste priem p het aantal priemen q in [M/p, 2M/p)).
Stapkosten geijkt met code/r19_07_ijk.c (gcc -O2, deze machine) en results/r15_06_hyperbool.txt."""
import math, time, sys
t0 = time.time()
sys.path.insert(0, 'code')
from r14_common import zeef
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

def li(x):
    if x < 3: return 0.0
    L = math.log(x); return x / L * (1 + 1/L + 2/L**2 + 6/L**3 + 24/L**4)
M = 10**15
PMAX = math.isqrt(2 * M) + 1
s = zeef(PMAX)
primes = [p for p in range(3, PMAX + 1) if s[p]]
P(f"M = 10^15 (m ∈ [M, 2M]); priemen p ≤ √(2M) = {PMAX}: {len(primes)} (zeef {time.time()-t0:.1f} s)")
# gewicht per p: aantal q priem in [max(M/p, p+1), 2M/p)
W = []; tot = 0.0
for p in primes:
    lo = max(M / p, p + 1); hi = 2 * M / p
    if hi <= lo: continue
    w = li(hi) - li(lo)
    if w > 0: W.append((p, w)); tot += w
# bundel de 2,7 miljoen priemen in log-bakken (breedte 0,5 %) om de portefeuille-scan < 60 s te houden; p ≤ 1000 blijft exact
bak = {}
for p, w in W:
    key = p if p <= 1000 else round(math.log(p) * 200)
    a_, b_ = bak.get(key, (0.0, 0.0)); bak[key] = (a_ + w, b_ + w * math.log(p))
W = sorted((math.exp(b_ / a_) if k > 1000 else k, a_) for k, (a_, b_) in bak.items())
P(f"gewichten gebundeld in {len(W)} bakken (p ≤ 1000 exact, daarboven log-bakken van 0,5 %)")
P(f"totaal gewicht (≈ aantal oneven semipriemen in [M,2M]) = {tot:.4e}; controle onafhankelijke schatting ≈ 2M ln ln M/ln M·½ ... (alleen orde)")
cum = 0.0; kw = {}
for p, w in W:
    cum += w
    for q_ in (0.1, 0.25, 0.5, 0.75, 0.9, 0.99):
        if q_ not in kw and cum >= q_ * tot: kw[q_] = p
P("kwantielen van de kleinste priem p: " + ", ".join(f"{int(k*100)} %: p ≤ {v:.3g}" for k, v in sorted(kw.items())))
P(f"aandeel p ≤ 7: {sum(w for p, w in W if p <= 7)/tot:.1%}; p ≤ 10³: {sum(w for p, w in W if p <= 1000)/tot:.1%}; p ≤ 10⁶: {sum(w for p, w in W if p <= 10**6)/tot:.1%}; p > 10⁷ (regime D en gebalanceerd): {sum(w for p, w in W if p > 10**7)/tot:.1%}")

# stapkosten (ns) uit ijking
NS = dict(proef=2.14, rho=9.9, hyper=1.25, lehman=135.0, squfof=30.0)   # squfof: schatting (niet gemeten), bekende methode
P("\nStapkosten (ns/stap, gemeten r19_07_ijk.c tenzij anders): proefdeling oneven delers 2,14; rho/Brent 9,9 (128-bit mulmod + batch-ggd); "
  "hyperbool 1,25 (r15_06: 8·10⁸ st/s met QR-tabellen); Lehman isqrt-toets 135; SQUFOF 30 (aanname, niet gemeten)")
# stappen per methode als functie van p (q = m/p met m ≈ 1,5 M)
def stappen(p, m=1.5 * M):
    q = m / p
    return dict(proef=(p - 1) / 2,                      # oneven delers tot p
                rho=4.0 * math.sqrt(p),                 # gemeten 12 798 bij p = 10^7 ≈ 4,05 √p (Brent incl. batch)
                hyper=(math.sqrt(q) - math.sqrt(p))**2 / 2 + 1,   # d + 1
                lehman=m ** (1/3),                      # bekende O(m^1/3), hier als vaste m^1/3 (geen p-afhankelijkheid)
                squfof=m ** 0.25)
# verwachtingen
E = {k: 0.0 for k in NS}; Et = {k: 0.0 for k in NS}
Emed = {}
for p, w in W:
    st = stappen(p)
    for k in NS: E[k] += w / tot * st[k]; Et[k] += w / tot * st[k] * NS[k] * 1e-9
P("\nVerwachte kosten over de hele verdeling (E[stappen], E[seconden]):")
for k in NS:
    P(f"  {k:8s}: E[stappen] = {E[k]:.3e}  E[tijd] = {Et[k]*1e3:.3f} ms")
# medianen (stappen bij mediane p)
pm = kw[0.5]; st = stappen(pm)
P(f"  bij de mediane p = {pm}: " + ", ".join(f"{k} {st[k]:.3g} st = {st[k]*NS[k]*1e-6:.3g} ms" for k in NS))
# regime D (p ≈ 10^7, q ≈ 10^8) en gebalanceerd A (p ≈ q ≈ 3·10^7)
for naam, p_, m_ in (("regime D", 10**7, 10**15), ("regime A (gebalanceerd, b = 10^5)", math.sqrt(10**15) - 10**5, 10**15), ("regime B", 10**6, 10**15), ("regime C", 10**3, 10**15)):
    st = stappen(p_, m_)
    P(f"  {naam}: " + ", ".join(f"{k} {st[k]:.3g} st = {st[k]*NS[k]*1e-6:.3g} ms" for k in NS))

# portefeuilles: (1) proefdeling tot X, dan rho; (2) hyperbool budget D, dan rho; (3) proefdeling tot X, dan hyperbool budget D, dan rho
def verwacht_portefeuille(X, D):
    tt = 0.0
    for p, w in W:
        st = stappen(p); t = 0.0
        if p <= X: t = (p - 1) / 2 * NS['proef']
        else:
            t = (X - 1) / 2 * NS['proef']
            if st['hyper'] <= D: t += st['hyper'] * NS['hyper']
            else: t += D * NS['hyper'] + st['rho'] * NS['rho']
        tt += w / tot * t
    return tt * 1e-9
P("\nPortefeuilles (verwachte tijd in ms):")
best = None
for X in (1, 10**2, 10**3, 10**4, 10**5, 10**6, 10**7):
    rij = []
    for D in (0, 10**4, 10**5, 10**6, 10**7, 10**8):
        v = verwacht_portefeuille(X, D); rij.append(f"D={D:.0e}: {v*1e3:.4f}")
        if best is None or v < best[0]: best = (v, X, D)
    P(f"  proefdeling tot X={X:.0e} → " + " | ".join(rij))
P(f"  optimum: proefdeling tot X = {best[1]:.0e}, hyperbool-budget D = {best[2]:.0e}, dan rho: E[tijd] = {best[0]*1e3:.4f} ms; "
  f"alleen rho: {Et['rho']*1e3:.4f} ms; alleen proefdeling {Et['proef']*1e3:.3f} ms; alleen hyperbool {Et['hyper']*1e3:.3f} ms")
# fijnere X-scan
fijn = min((verwacht_portefeuille(X, 0), X) for X in [int(10**(k/4)) for k in range(0, 29)])
P(f"  fijnere scan zonder hyperbool: X = {fijn[1]:.3g} → {fijn[0]*1e3:.4f} ms (winst t.o.v. alleen rho: {(1-fijn[0]/Et['rho'])*100:.1f} %)")
# ergste geval per methode (staart): p ≈ √(2M)
pw = primes[-1]; st = stappen(pw, 2 * M)
P(f"  ergste geval (p ≈ √(2M) = {pw}): rho {st['rho']*NS['rho']*1e-6:.3g} ms, proefdeling {st['proef']*NS['proef']*1e-6:.3g} ms, hyperbool {st['hyper']*NS['hyper']*1e-6:.3g} ms (d ≈ 0)")
P(f"\nSIQS (code/siqs.py) op 30 cijfers: 0,03 s zeef+algebra (results/siqs_schaal.txt), ~10³× duurder dan rho; eigen plek pas boven ~45 cijfers (idee 5).")
P(f"rekentijd {time.time()-t0:.1f} s")
open('results/r19_07.txt', 'w').write('\n'.join(out) + '\n')
