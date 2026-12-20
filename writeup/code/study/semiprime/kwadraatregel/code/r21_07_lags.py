"""Ronde 21, idee 7: geheugen I(p_k; p_{k+j}) over lags j = 1..30, met nulmodellen (Cramér-lagen)."""
import sys, os, math, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000
KL = [3, 5, 7, 11, 13, 17]          # 17 = klasse ≥ 17
def kl(p): return min(p, 17)
def semis_from(S, lim=LIM):
    """S: gesorteerde lijst 'priemen' (oneven). Alle p<q, pq ≤ lim; label = kleinste factor."""
    out = []
    for i, p in enumerate(S):
        if p * p > lim: break
        for q in S[i+1:]:
            if p * q > lim: break
            out.append((p * q, p))
    out.sort(); return [kl(p) for _, p in out]
def mi(seq, j):
    n = len(seq) - j
    C = {}; A = {}; B = {}
    for i in range(n):
        a, b = seq[i], seq[i + j]
        C[(a, b)] = C.get((a, b), 0) + 1; A[a] = A.get(a, 0) + 1; B[b] = B.get(b, 0) + 1
    I = 0.0
    for (a, b), c in C.items():
        I += c / n * math.log2(c * n / (A[a] * B[b]))
    k = len(A) * len(B) - len(A) - len(B) + 1
    return I - k / (2 * n * math.log(2))      # Miller–Madow-biascorrectie
def cramer(lim, rnd, keep=100, wiel=False):
    """Echte oneven priemen ≤ keep, daarboven oneven n met kans 2/ln n; wiel=True: alleen n coprime met 30, kans (30/8)/ln n."""
    S = [p for p in priemen(keep) if p > 2]
    n = keep + 1 if keep % 2 == 0 else keep + 2
    while n <= lim:
        if wiel:
            if n % 3 and n % 5 and rnd.random() < 3.75 / math.log(n): S.append(n)
        elif rnd.random() < 2 / math.log(n): S.append(n)
        n += 2
    return S
def lagen_onafh(lim, rnd, keep=100):
    """Model A: elke laag p krijgt een eigen Cramér-trekking van q's (geen gedeelde priemverzameling)."""
    Pp = [p for p in priemen(int(lim ** 0.5) + 1) if p > 2]
    out = []
    for p in Pp:
        q = p + 2
        while p * q <= lim:
            if (q <= keep and q in SMALLSET) or (q > keep and rnd.random() < 2 / math.log(q)): out.append((p * q, p))
            q += 2
    out.sort(); return [kl(p) for _, p in out]
SMALLSET = set(p for p in priemen(100) if p > 2)

real_P = [p for p in priemen(LIM // 3) if p > 2]
real = semis_from(real_P)
P(f"echte oneven semipriemen ≤ {LIM}: {len(real)}; klassen {KL} (17 = ≥17)")
LAGS = list(range(1, 31))
I_real = [mi(real, j) for j in LAGS]
rnd = random.Random(1)
sh = list(real); rnd.shuffle(sh); I_sh = [mi(sh, j) for j in (1, 5, 30)]
P(f"geschud (biasgecorrigeerd): {['%.5f' % x for x in I_sh]} bit")
# nulmodellen
NS = 5
I_B = [[0.0]*len(LAGS) for _ in range(NS)]; I_A = [[0.0]*len(LAGS) for _ in range(NS)]; I_C = [[0.0]*len(LAGS) for _ in range(NS)]; nB = []; nA = []; nC = []
for s in range(NS):
    r = random.Random(100 + s)
    sB = semis_from(cramer(LIM // 3, r)); nB.append(len(sB))
    for jj, j in enumerate(LAGS): I_B[s][jj] = mi(sB, j)
    sA = lagen_onafh(LIM, random.Random(200 + s)); nA.append(len(sA))
    for jj, j in enumerate(LAGS): I_A[s][jj] = mi(sA, j)
    sC = semis_from(cramer(LIM // 3, random.Random(300 + s), wiel=True)); nC.append(len(sC))
    for jj, j in enumerate(LAGS): I_C[s][jj] = mi(sC, j)
def ms(col): 
    m = sum(col)/len(col); sd = (sum((x-m)**2 for x in col)/max(1, len(col)-1))**0.5; return m, sd
P(f"model B (gedeelde Cramér-priemen > 100): {sum(nB)/NS:.0f} semipriemen; model A (onafhankelijke lagen): {sum(nA)/NS:.0f}; model C (wiel-Cramér, coprime met 30): {sum(nC)/NS:.0f}")
P("\n lag   I_echt    I_B(gedeeld)      I_A(onafh.)     I_C(wiel 30)      echt−B     echt−C")
for jj, j in enumerate(LAGS):
    mB, sB_ = ms([I_B[s][jj] for s in range(NS)]); mA, sA_ = ms([I_A[s][jj] for s in range(NS)]); mC, sC_ = ms([I_C[s][jj] for s in range(NS)])
    P(f"  {j:2d}  {I_real[jj]:.5f}   {mB:.5f}±{sB_:.5f}   {mA:.5f}±{sA_:.5f}   {mC:.5f}±{sC_:.5f}   {I_real[jj]-mB:+.5f}   {I_real[jj]-mC:+.5f}")
# vervalvorm: fit op j = 1..30 waar I > 0
xs = [j for j, I in zip(LAGS, I_real) if I > 0]; ys = [I for I in I_real if I > 0]
def fit(x, y):
    n = len(x); mx = sum(x)/n; my = sum(y)/n
    sxy = sum((a-mx)*(b-my) for a, b in zip(x, y)); sxx = sum((a-mx)**2 for a in x); syy = sum((b-my)**2 for b in y)
    sl = sxy/sxx; ic = my - sl*mx; r2 = sxy*sxy/(sxx*syy); return sl, ic, r2
se, ie, r2e = fit(xs, [math.log(v) for v in ys]); sp, ip, r2p = fit([math.log(v) for v in xs], [math.log(v) for v in ys])
P(f"\nverval echt: exponentieel I ∝ exp({se:.3f}·j) R²={r2e:.3f} (halfwaardetijd {math.log(2)/-se if se<0 else float('inf'):.1f} lags); machtswet I ∝ j^{sp:.2f} R²={r2p:.3f}")
P(f"som over lags 1..30: echt {sum(I_real):.4f} bit, B {sum(ms([I_B[s][jj] for s in range(NS)])[0] for jj in range(len(LAGS))):.4f}, A {sum(ms([I_A[s][jj] for s in range(NS)])[0] for jj in range(len(LAGS))):.4f}, C {sum(ms([I_C[s][jj] for s in range(NS)])[0] for jj in range(len(LAGS))):.4f}")
# verval van het wielmodel
xsC = [j for j, I in zip(LAGS, [ms([I_C[s][jj] for s in range(NS)])[0] for jj in range(len(LAGS))]) if I > 0]
ysC = [I for I in [ms([I_C[s][jj] for s in range(NS)])[0] for jj in range(len(LAGS))] if I > 0]
if len(xsC) > 3:
    sC2, iC2, r2C = fit([math.log(v) for v in xsC], [math.log(v) for v in ysC]); P(f"machtswet wielmodel: I ∝ j^{sC2:.2f} R²={r2C:.3f} (lags met I>0: {len(xsC)})")
# welke cellen dragen het verschil echt−B bij lag 1?
def cellen(seq, j=1):
    n = len(seq)-j; C = {}; A = {}; B = {}
    for i in range(n):
        a, b = seq[i], seq[i+j]; C[(a,b)] = C.get((a,b),0)+1; A[a]=A.get(a,0)+1; B[b]=B.get(b,0)+1
    return {k: c/n/(A[k[0]]/n*B[k[1]]/n) for k, c in C.items()}
cr = cellen(real); cb = cellen(semis_from(cramer(LIM//3, random.Random(300), wiel=True)))
P("\nverhouding waargenomen/onafhankelijk bij lag 1, echt (model C wiel):")
P("      " + "".join(f"{b:>12d}" for b in KL))
for a in KL:
    P(f"  {a:2d}  " + "".join(f"{cr.get((a,b),0):5.2f}({cb.get((a,b),0):4.2f})" for b in KL))
P(f"\nrekentijd {time.time()-t0:.1f} s")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'r21_07.txt'), 'w').write('\n'.join(out) + '\n')
