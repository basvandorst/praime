"""Ronde 28, idee 6 (vervolg): is de kruiscovariantie lagen × rest echt? Toetsen op results/r28_06_raw27*.bin (code/r28_06_kruiscov27.c):
(1) per kleine laag de correlatie met de rest; (2) de rest in drie delen (p in (97,10³], (10³,10⁴], (10⁴,√x]) onderling; (3) Cramér-model (willekeurige 'priemen'
boven 100, twee zaden): verschijnt de covariantie ook zonder priemstructuur? (4) andere vensterfase (LO + H/2). Detrending: lokaal gemiddelde ±K."""
import math, os, time, array
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LAG = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]; NL = 27
def load(fn):
    raw = array.array('H'); raw.frombytes(open(fn,'rb').read()); return [raw[l::NL] for l in range(NL)]
def aggregate(cols, f): return [[sum(c[i*f:(i+1)*f]) for i in range(len(c)//f)] for c in cols]
def detrend_local(col, K):
    n = len(col); pref = [0.0]
    for c in col: pref.append(pref[-1] + c)
    return [col[w] - (pref[min(n, w+K+1)] - pref[max(0, w-K)]) / (min(n, w+K+1) - max(0, w-K)) for w in range(n)]
def cov(u, v, k=0):
    n = len(u) - k; mu = sum(u[:n])/n; mv = sum(v[k:k+n])/n
    return sum((a-mu)*(b-mv) for a, b in zip(u[:n], v[k:k+n])) / (n-1)
def corr(u, v, k=0): return cov(u, v, k) / math.sqrt(cov(u, u) * cov(v, v))
P("# Ronde 28 idee 6, vervolg: kruiscovariantie lagen × rest — per laag, rest in delen, Cramér-model, vensterfase")
def analyse(fn, label):
    cols0 = load(fn)
    P(f"\n=== {label} ({fn}) ===")
    for f, H in ((100, 10**5), (1000, 10**6)):
        cols = aggregate(cols0, f); n = len(cols[0]); K = max(5, min(200, n // 40))
        res = [detrend_local(c, K) for c in cols]; means = [sum(c)/n for c in cols]
        small = [sum(res[l][w] for l in range(24)) for w in range(n)]
        rest = [sum(res[l][w] for l in range(24, 27)) for w in range(n)]
        tot = [s + r for s, r in zip(small, rest)]; mt = sum(means)
        vt = cov(tot, tot); vl = sum(cov(r, r) for r in res)
        P(f"  H = {H}: {n} vensters, se ≈ {1/math.sqrt(n):.3f}; var/gem alles {vt/mt:.4f}, kruisterm {(vt-vl)/mt:+.4f} ({(vt-vl)/vt:+.1%}); corr(Σ3..97, rest) = {corr(small, rest):+.3f}, lag 1 {corr(small, rest, 1):+.3f}")
        P("    corr(laag p, rest): " + ' '.join(f"p={LAG[l]}: {corr(res[l], rest):+.3f}" for l in (0, 1, 2, 5, 10, 14, 20, 23)))
        names = ['(97,10³]', '(10³,10⁴]', '(10⁴,√x]']
        P("    rest-delen: gemiddelden " + ', '.join(f"{names[i]} {means[24+i]:.0f}" for i in range(3)) + "; corr onderling " +
          ', '.join(f"{names[i]}×{names[j]} {corr(res[24+i], res[24+j]):+.3f}" for i in range(3) for j in range(i+1, 3)) +
          "; corr(Σ3..97, deel) " + ', '.join(f"{names[i]} {corr(small, res[24+i]):+.3f}" for i in range(3)))
analyse('results/r28_06_raw27.bin', 'echte priemen')
analyse('results/r28_06_raw27_fase.bin', 'echte priemen, vensterfase LO + H/2')
analyse('results/r28_06_raw27_cramer1.bin', 'Cramér-model zaad 1 (willekeurige priemen boven 100)')
analyse('results/r28_06_raw27_cramer2.bin', 'Cramér-model zaad 2')
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r28_06b.txt', 'w').write('\n'.join(out) + '\n')

# ---- mechanisme: zeeffluctuatie. R5(w) = # oneven n in venster zonder priemfactor 5..97, R3(w) = idem zonder 3..97 (code/r28_06_ruw.c).
out.append(''); P("=== mechanisme: deelt het venster een zeeffluctuatie? R5 = # oneven n zonder factor 5..97, R3 = zonder 3..97 ===")
rawr = array.array('H'); rawr.frombytes(open('results/r28_06_ruw.bin','rb').read()); R5_0 = rawr[0::2]; R3_0 = rawr[1::2]
cols0 = load('results/r28_06_raw27.bin')
def pcorr(u, v, z):   # partiële correlatie van u en v gegeven z
    ruv, ruz, rvz = corr(u, v), corr(u, z), corr(v, z)
    return (ruv - ruz*rvz) / math.sqrt((1-ruz**2)*(1-rvz**2))
for f, H in ((10, 10**4), (100, 10**5), (1000, 10**6)):
    cols = aggregate(cols0, f); n = len(cols[0]); K = max(5, min(200, n // 40))
    R5 = detrend_local([sum(R5_0[i*f:(i+1)*f]) for i in range(n)], K); R3 = detrend_local([sum(R3_0[i*f:(i+1)*f]) for i in range(n)], K)
    res = [detrend_local(c, K) for c in cols]
    small = [sum(res[l][w] for l in range(24)) for w in range(n)]; rest = [sum(res[l][w] for l in range(24, 27)) for w in range(n)]
    mR5 = sum(sum(R5_0[i*f:(i+1)*f]) for i in range(n)) / n; mR3 = sum(sum(R3_0[i*f:(i+1)*f]) for i in range(n)) / n
    P(f"  H = {H}: R5 gemiddeld {mR5:.0f} (sd {math.sqrt(cov(R5,R5)):.1f}, var/gem {cov(R5,R5)/mR5:.3f}), R3 gemiddeld {mR3:.0f} (sd {math.sqrt(cov(R3,R3)):.1f}, var/gem {cov(R3,R3)/mR3:.3f}); se ≈ {1/math.sqrt(n):.3f}")
    P(f"    corr(laag 3, R5) {corr(res[0], R5):+.3f}, corr(laag 3, R3) {corr(res[0], R3):+.3f}, corr(Σ3..97, R5) {corr(small, R5):+.3f}, corr(rest, R3) {corr(rest, R3):+.3f}, corr(rest, R5) {corr(rest, R5):+.3f}, corr(R3, R5) {corr(R3, R5):+.3f}")
    P(f"    corr(Σ3..97, rest) {corr(small, rest):+.3f} → partieel gegeven R5 {pcorr(small, rest, R5):+.3f}, gegeven R3 {pcorr(small, rest, R3):+.3f}")
open('results/r28_06b.txt', 'w').write('\n'.join(out) + '\n')
