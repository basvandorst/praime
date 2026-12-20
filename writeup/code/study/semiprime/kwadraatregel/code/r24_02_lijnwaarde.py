"""Ronde 24, idee 2: wat is de lijn waard? H(theta | m in venster [M, 2M]) in bits met de half-discrete verdeling (18.10): gewicht per kleinste
priem p = aantal priemen q in [max(M/p, p+1), 2M/p). theta = 1/2 ln(q/p) is gegeven m een functie van p, dus H(theta|m) = H(p|m).
Vergelijk met log2(aantal kandidaten a in [ceil(sqrt m), (m+9)/6]) en met log2 van het aantal semipriemen in het venster.
Exact (telling) voor M <= 1e5 uit de lijst; li-benadering voor alle M, gevalideerd op M = 1e3 ... 1e5."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import semipriemen
from r14_common import zeef
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
def li(x):
    if x < 3: return 0.0
    Lx = math.log(x); return x / Lx * (1 + 1/Lx + 2/Lx**2 + 6/Lx**3 + 24/Lx**4)
def H(ws):
    tot = sum(ws); return -sum(w/tot*math.log2(w/tot) for w in ws if w > 0)
pr("# Ronde 24 idee 2: H(theta | m in [M, 2M]) in bits (half-discrete verdeling 18.10: p-gewicht = #priemen q in [max(M/p, p+1), 2M/p)); theta is gegeven m een functie van p.")
pr("# Vergelijking: log2(#kandidaten a) met a in [ceil(sqrt m), (m+9)/6] bij m = 1,5 M (uniforme prior), en 2^H = effectief aantal 'even waarschijnlijke' kleinste priemen.")
# exact uit de lijst
S = semipriemen(300000)
pr("\nValidatie li-benadering tegen exacte telling (oneven semipriemen, kwadraten p = q uitgesloten zoals in het veld):")
PM = math.isqrt(2*10**15) + 1
sv = zeef(PM); primes = [p for p in range(3, PM + 1) if sv[p]]
pr(f"  priemen tot sqrt(2e15) = {PM}: {len(primes)} (zeef {time.time()-t0:.1f} s)")
def gewichten(M):
    ws = []; ps = []
    for p in primes:
        if p*p >= 2*M: break
        lo = max(M/p, p + 1); hi = 2*M/p
        if hi <= lo: continue
        w = li(hi) - li(lo)
        if w > 0: ws.append(w); ps.append(p)
    return ps, ws
for M in (1000, 10000, 100000):
    V = [t for t in S if M <= t[0] < 2*M]
    cnt = {}
    for m, p, q in V: cnt[p] = cnt.get(p, 0) + 1
    He = H(list(cnt.values())); ps, ws = gewichten(M); Hl = H(ws)
    pr(f"  M = {M:>7}: {len(V)} semipriemen, H exact = {He:.3f} bit, H(li) = {Hl:.3f} bit, aantal (li) = {sum(ws):.0f}; verschil {Hl-He:+.3f} bit")
pr("\nH(theta|m) tegen de uniforme kandidaatprior, M = 1e3 ... 1e15:")
pr(f"{'M':>7}{'#semipr [M,2M]':>16}{'H(p|m) bit':>12}{'2^H':>10}{'mediaan p':>11}{'log2 #a':>9}{'log2 #a - H':>13}{'P(p<=7)':>9}{'P(p<=1e3)':>10}")
rows = []
for e in range(3, 16):
    M = 10**e; ps, ws = gewichten(M); tot = sum(ws); h = H(ws)
    cum = 0.0; med = None
    for p, w in zip(ps, ws):
        cum += w
        if med is None and cum >= tot/2: med = p
    m = 1.5*M; na = (m + 9)/6 - math.isqrt(int(m))
    p7 = sum(w for p, w in zip(ps, ws) if p <= 7)/tot; p1000 = sum(w for p, w in zip(ps, ws) if p <= 1000)/tot
    rows.append((M, h, na))
    pr(f"{M:>7.0e}{tot:>16.3e}{h:>12.3f}{2**h:>10.1f}{med:>11}{math.log2(na):>9.2f}{math.log2(na)-h:>13.2f}{p7:>9.3f}{p1000:>10.3f}")
# groei van H
pr("\nGroei: H(p|m) tegen log2 ln M en log2 log2(M):")
for M, h, na in rows[::3]:
    pr(f"  M = {M:.0e}: H = {h:.2f}; log2(ln M) = {math.log2(math.log(M)):.2f}; H/log2(ln M) = {h/math.log2(math.log(M)):.3f}")
import statistics
xs = [math.log2(math.log(M)) for M, h, na in rows]; ys = [h for M, h, na in rows]
n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
sl = sum((x-mx)*(y-my) for x, y in zip(xs, ys))/sum((x-mx)**2 for x in xs); ic = my - sl*mx
pr(f"  fit H = {sl:.3f} log2(ln M) + {ic:+.3f} (de verdeling van de kleinste priem van een semipriem heeft dichtheid ~ 1/(p ln p) op [3, sqrt m], genormeerd met ln ln m: entropie ~ log2(ln m) + O(1); bekend als de Erdős–Kac-achtige verdeling van de kleinste priemfactor, hier alleen de entropie).")
pr("\nWat 'op een rechte liggen' aan f toevoegt boven m: 0 bit. In elke as-keuze zonder m is de rechte (of hyperbool) de meetkundige plaats van alle (p', q') met p'q' = m,")
pr("dus de gebeurtenis 'de stip ligt op de rechte van m' heeft kans 1 gegeven m en verschuift geen enkele posterior over theta: I(lijn; theta | m) = H(theta|m) - H(theta|m, lijn) = 0.")
pr("Wat wel telt is de positie OP de rechte (theta), en die kost H(theta|m) bit — bij 30 cijfers (M = 1e15) " + f"{rows[-1][1]:.1f} bit tegen {math.log2(rows[-1][2]):.1f} bit voor een uniforme gok over a:")
pr("de half-discrete verdeling maakt f gemiddeld veel goedkoper dan de uniforme prior suggereert (dat is 19.7: mediaan p = 281), maar de rechte zelf draagt daar niets aan bij.")
def Hex(m):
    cnt = {}
    for mm, p, q in S:
        if m <= mm < 2*m: cnt[p] = cnt.get(p, 0) + 1
    return H(list(cnt.values())), sum(cnt.values())
pr("Puzzelrijen (exact geteld in [m, 2m]): " + "; ".join(f"m = {m}: {Hex(m)[1]} semipriemen, H = {Hex(m)[0]:.2f} bit" for m in (15, 21, 39, 65, 91, 115, 209)) + " — bij zulke kleine m is de 'lijn' een handvol roosterpunten en de uniforme prior (log2 #a = " + ", ".join(f"{math.log2(max(1,(m+9)/6 - math.isqrt(m))):.1f}" for m in (15, 21, 39, 65, 91, 115, 209)) + " bit) nauwelijks groter.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r24_02.txt', 'w').write('\n'.join(out) + '\n')
