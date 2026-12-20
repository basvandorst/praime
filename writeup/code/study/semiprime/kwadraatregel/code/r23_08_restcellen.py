"""Ronde 23, idee 8: waar zit het restgeheugen? Per cel (p, p') van de overgangsmatrix van de kleinste priem van opeenvolgende oneven semipriemen (lag 1, 2, 3):
gemeten minus wiel-2310-Granville–Cramér-model (10 trekkingen). Model-semipriemen worden per m ontdubbeld (label = kleinste modelpriem), want Cramér-'priemen' zijn
vaak samengesteld en geven dubbele m (zie ronde 23.7). Toets: zijn opeenvolgende 3q, 3q' met q' = q + 2 (priemtweelingen, gat 6) het overschot in cel (3, 3)?"""
import sys, os, math, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000; KEEP = 100; W = 2310; cW = 2310 / 480
KL = [3, 5, 7, 11, 13, 17]
def kl(p): return p if p <= 13 else 17
def semis(S):
    d = {}
    for i, p in enumerate(S):
        if p * p > LIM: break
        for q in S[i+1:]:
            if p * q > LIM: break
            if p * q not in d: d[p * q] = p     # S oplopend: eerste p is de kleinste
    return sorted(d.items())
def cramer(rnd):
    S = [p for p in priemen(KEEP) if p > 2]; n = KEEP + 1
    while n <= LIM // 3:
        if math.gcd(n, W) == 1 and rnd.random() < cW / math.log(n): S.append(n)
        n += 2
    return S
def joint(seq, j):
    C = {}; n = len(seq) - j
    for i in range(n):
        k = (seq[i], seq[i + j]); C[k] = C.get(k, 0) + 1
    return C, n
def mi_cells(C, n):
    A = {}; B = {}
    for (a, b), c in C.items(): A[a] = A.get(a, 0) + c; B[b] = B.get(b, 0) + c
    return {k: c / n * math.log2(c * n / (A[k[0]] * B[k[1]])) for k, c in C.items()}, A, B
real = semis([p for p in priemen(LIM // 3) if p > 2]); lab = [kl(p) for _, p in real]; ms = [m for m, _ in real]
P(f"echte oneven semipriemen ≤ {LIM}: {len(real)}; klassen {KL} (17 = ≥ 17); wiel-2310-model, echte priemen ≤ {KEEP}, 10 trekkingen, ontdubbeld per m")
NS = 10; models = []
for s in range(NS):
    sm = semis(cramer(random.Random(4242 + s))); models.append(([kl(p) for _, p in sm], [m for m, _ in sm]))
P(f"model: {sum(len(l) for l, _ in models)/NS:.0f} semipriemen gemiddeld (ontdubbeld; met dubbele ~52 000)")
def msd(v):
    m = sum(v) / len(v); sd = (sum((x - m) ** 2 for x in v) / max(1, len(v) - 1)) ** 0.5; return m, sd
tot_rest = 0.0
for j in (1, 2, 3):
    C, n = joint(lab, j); cr, A, B = mi_cells(C, n); I_real = sum(cr.values())
    mc = {k: [] for k in cr}; Im = []; cnts = {k: [] for k in cr}
    for l, _ in models:
        Cm, nm = joint(l, j); cm, _, _ = mi_cells(Cm, nm); Im.append(sum(cm.values()))
        for k in cr: mc[k].append(cm.get(k, 0.0)); cnts[k].append(Cm.get(k, 0) * n / nm)
    Imm, Isd = msd(Im)
    P(f"\n=== lag {j}: I echt {I_real:.5f} bit, model {Imm:.5f} ± {Isd:.5f} (z = {(I_real-Imm)/Isd:+.1f}), rest {I_real-Imm:+.5f} bit")
    tot_rest += I_real - Imm
    rows = []
    for k in cr:
        m_, sd_ = msd(mc[k]); cm_, csd_ = msd(cnts[k]); rows.append((k, C[k], cm_, csd_, (C[k] - cm_) / csd_ if csd_ > 0 else 0, cr[k], m_, cr[k] - m_))
    rows.sort(key=lambda r: -abs(r[7]))
    P("  cel (p,p')   echt    model ± sd        z     | MI-bijdrage echt   model     verschil (bit)")
    for k, c, cm_, csd_, z, mi_r, mi_m, dmi in rows[:8]:
        P(f"  {str(k):10s} {c:6d} {cm_:8.0f} ± {csd_:5.0f} {z:+6.1f} | {mi_r:+.5f}  {mi_m:+.5f}  {dmi:+.5f}")
    P(f"  som |verschil| over alle cellen {sum(abs(r[7]) for r in rows):.5f}; cellen met p = p' samen {sum(r[7] for r in rows if r[0][0]==r[0][1]):+.5f}, cellen met een 3 (p ≠ p') {sum(r[7] for r in rows if 3 in r[0] and r[0][0]!=r[0][1]):+.5f}")
P(f"\nrest som lags 1–3: {tot_rest:+.5f} bit (ronde 22.7 met dubbele m: ≈ +0,005 bit over lags 1–30)")
# variant mét dubbele m (zoals ronde 22.7): elke (p, q)-combinatie als eigen element in de gesorteerde reeks
def semis_dup(S):
    o = []
    for i, p in enumerate(S):
        if p * p > LIM: break
        for q in S[i+1:]:
            if p * q > LIM: break
            o.append((p * q, p))
    return sorted(o)
models_dup = []
for s_ in range(NS):
    sm = semis_dup(cramer(random.Random(4242 + s_))); models_dup.append(([kl(p) for _, p in sm], [m for m, _ in sm]))
P(f"variant met dubbele m (als 22.7): {sum(len(l) for l, _ in models_dup)/NS:.0f} elementen; I per lag echt / model±sd: " + '; '.join(f"lag {j}: {mi_cells(*joint(lab, j))[0] and sum(mi_cells(*joint(lab, j))[0].values()):.5f} / {msd([sum(mi_cells(*joint(l, j))[0].values()) for l, _ in models_dup])[0]:.5f}±{msd([sum(mi_cells(*joint(l, j))[0].values()) for l, _ in models_dup])[1]:.5f}" for j in (1, 2, 3)))
P(f"  → het teken van de 'rest' hangt af van de behandeling van dubbele producten in het model: met dubbele +, ontdubbeld −; de rest van 22.7 (≈ 0,005 bit) is dus niet robuust.")
# toets: (3,3) op lag 1 met gat 6 = priemtweelingen (3q, 3q+6) zonder semipriem ertussen
def gap33(labs, mm):
    g6 = 0; g_other = 0
    for i in range(len(mm) - 1):
        if labs[i] == 3 and labs[i + 1] == 3:
            if mm[i + 1] - mm[i] == 6: g6 += 1
            else: g_other += 1
    return g6, g_other
r6, ro = gap33(lab, ms); mv = [gap33(l, mm) for l, mm in models]
m6, s6 = msd([v[0] for v in mv]); mo, so = msd([v[1] for v in mv])
P(f"\ncel (3,3) op lag 1: gat 6 (3q, 3(q+2), q en q+2 priemtweeling, geen semipriem ertussen): echt {r6}, model {m6:.0f} ± {s6:.0f} (z = {(r6-m6)/s6:+.1f}); andere gaten: echt {ro}, model {mo:.0f} ± {so:.0f} (z = {(ro-mo)/so:+.1f})")
mv2 = [gap33(l, mm) for l, mm in models_dup]; m6b, s6b = msd([v[0] for v in mv2])
P(f"  cel (3,3) gat 6 in de variant met dubbele m: model {m6b:.0f} ± {s6b:.0f} tegen echt {r6}")
# hoeveel priemtweelingen (q, q+2) met 3q ≤ LIM zijn er, en hoeveel daarvan zijn 'aaneengesloten' in de semipriemreeks
PRs = set(priemen(LIM // 3)); tw = [q for q in priemen(LIM // 3) if q > 3 and q + 2 in PRs]
sidx = {m: i for i, m in enumerate(ms)}
adj = sum(1 for q in tw if 3 * q in sidx and 3 * q + 6 in sidx and sidx[3 * q + 6] - sidx[3 * q] == 1)
P(f"priemtweelingen (q, q+2) met 3q ≤ {LIM}: {len(tw)}; daarvan {adj} met 3q en 3q+6 opeenvolgend in de semipriemreeks ({adj/len(tw):.3f}); HL-tweelingconstante 2C₂ = 1,320 tegen wiel-11-constante {2*(3/4)*(15/16)*(35/36)*(99/100):.3f}")
# (3,5)/(5,3) op lag 1 met gat 2: semipriem-tweelingen 3q, 5q' aaneengesloten
def gap2(labs, mm, a, b):
    return sum(1 for i in range(len(mm) - 1) if labs[i] == a and labs[i + 1] == b and mm[i + 1] - mm[i] == 2)
for (a, b) in ((3, 5), (5, 3), (3, 7), (7, 3)):
    r = gap2(lab, ms, a, b); mm_, ss_ = msd([gap2(l, mm, a, b) for l, mm in models])
    P(f"cel {(a,b)} lag 1 met gat 2 (semipriem-tweeling): echt {r}, model {mm_:.0f} ± {ss_:.0f} (z = {(r-mm_)/ss_:+.1f})")
P("\nLezing: na ontdubbeling van het model en met de singuliere reeks tot ℓ = 11 in het wiel blijft er per cel weinig over; wat overblijft zit in de diagonaal (p = p', gat 2p) en is")
P("de 2C₂-tweelingvoorkeur van echte priemen (bekend, Hardy–Littlewood) die een wiel tot 11 maar voor 97,5 % reproduceert (1,353 tegen 1,320) plus de restfactoren ℓ > 11.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r23_08.txt', 'w').write('\n'.join(out) + '\n')
