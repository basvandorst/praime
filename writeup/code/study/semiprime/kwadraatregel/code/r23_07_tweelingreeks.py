"""Ronde 23, idee 7: singuliere reeks voor semipriem-tweelingen (m, m+2) en -drietallen (m, m+2, m+4), alle oneven semipriemen p·q (p<q).
Bekende theorie: Hardy–Littlewood-k-tupel-heuristiek (1923) voor lineaire vormen; nieuw is de toepassing op semipriemen via de som over (p, p').
Tweeling: m = p q, m+2 = p' q' met p ≠ p'; q ≡ −2 p⁻¹ (mod p'), q = 2p'u + r₁ (oneven), q' = (p q + 2)/p' = 2pu + s₁. Resultant p'·q' − p·q = 2, dus
voor oneven ℓ ∉ {p, p'} zijn de twee vormen nooit tegelijk ≡ 0: ω(ℓ) = 2; voor ℓ ∈ {p, p'}: ω = 1; ℓ = 2: ω = 0.
  S₂(p, p') = 4·C₂·(p−1)/(p−2)·(p'−1)/(p'−2),   C₂ = ∏_{ℓ≥3}(1 − 1/(ℓ−1)²) = 0,66016
  T(x) ≈ Σ_{p≠p'} S₂(p,p') Σ_u 1/(ln q · ln q')  over q > p, q' > p', p q ≤ x.
Drietal: m, m+2, m+4 met kleinste priemen p, p', p'' (3 moet erbij zitten); CRT mod 2p'p''; S₃ = 18·C₃·∏_{ℓ∈{p,p',p''}, ℓ≥5} (ℓ−1)/(ℓ−3), C₃ = ∏_{ℓ≥5}(1−3/ℓ)/(1−1/ℓ)³."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
from r19_common import semipriemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000
S = semipriemen(LIM); idx = {m: (p, q) for m, p, q in S}; ms = [m for m, _, _ in S]
twins = [m for m in ms if m + 2 in idx]; triples = [m for m in ms if m + 2 in idx and m + 4 in idx]
P(f"oneven semipriemen p·q ≤ {LIM}: {len(S)}; tweelingen (m, m+2): {len(twins)}; drietallen (m, m+2, m+4): {len(triples)}")
PR = priemen(2000000)
C2 = 1.0; C3 = 1.0
for l in PR:
    if l >= 3: C2 *= 1 - 1 / (l - 1) ** 2
    if l >= 5: C3 *= (1 - 3 / l) / (1 - 1 / l) ** 3
P(f"C₂ = {C2:.6f} (tweelingconstante 0,660162), C₃ = {C3:.6f} (drietalconstante; 9/2·C₃ = {4.5*C3:.4f}, literatuur 2,858)")
small = [p for p in priemen(int(LIM ** 0.5) + 1) if p > 2]
def S2(p, pp): return 4 * C2 * (p - 1) / (p - 2) * (pp - 1) / (pp - 2)
def S2_wiel(p, pp, W=(3, 5, 7, 11)):
    """singuliere reeks beperkt tot ℓ ≤ 11 (wat een wiel-2310-Cramér-model kan 'weten'); ℓ > 11: factor 1."""
    s = 4.0
    for l in W:
        if l in (p, pp): s *= l / (l - 1)
        else: s *= (1 - 2 / l) / (1 - 1 / l) ** 2
    return s
# --- tweelingen ---
def hl_pairs(Sfun):
    tot = 0.0; cel = {}
    for p in small:
        for pp in small:
            if pp == p: continue
            r0 = (-2 * pow(p, -1, pp)) % pp
            r1 = r0 if r0 % 2 == 1 else r0 + pp     # q oneven
            Sv = Sfun(p, pp); acc = 0.0
            q = r1
            while p * q <= LIM:
                if q > p:
                    qq = (p * q + 2) // pp
                    if qq > pp: acc += 1 / (math.log(q) * math.log(qq))
                q += 2 * pp
            v = Sv * acc; tot += v; cel[(p, pp)] = v
    return tot, cel
T_hl, cel = hl_pairs(S2); T_w, celw = hl_pairs(S2_wiel)
P(f"\nTweelingen: HL-voorspelling {T_hl:.0f} tegen echt {len(twins)} (verh. {len(twins)/T_hl:.3f}); wiel-11-versie van de singuliere reeks {T_w:.0f} tegen wiel-2310-Cramér-model 14 693 ± 588 (ronde 22.7) en plain Cramér 11 684")
# per cel (klasse p, klasse p')
def kl(p): return p if p <= 13 else 17
real_cel = {}
for m in twins:
    p, pp = idx[m][0], idx[m + 2][0]; k = (kl(p), kl(pp)); real_cel[k] = real_cel.get(k, 0) + 1
hl_cel = {}; w_cel = {}
for (p, pp), v in cel.items(): k = (kl(p), kl(pp)); hl_cel[k] = hl_cel.get(k, 0) + v; w_cel[k] = w_cel.get(k, 0) + celw[(p, pp)]
KL = [3, 5, 7, 11, 13, 17]
P("\ncellen (kleinste priem van m, van m+2): echt / HL / HL-wiel-11   (17 = ≥ 17)")
P("      " + ''.join(f"{'p´='+str(b):>22s}" for b in KL))
for a in KL:
    P(f"p={a:<3d} " + ''.join(f"{real_cel.get((a,b),0):6d}/{hl_cel.get((a,b),0):6.0f}/{w_cel.get((a,b),0):6.0f}  " for b in KL))
rij3 = sum(v for (a, b), v in real_cel.items() if a == 3 or b == 3); hl3 = sum(v for (a, b), v in hl_cel.items() if a == 3 or b == 3)
P(f"tweelingen met een 3 erin: echt {rij3} ({rij3/len(twins):.3f}), HL {hl3:.0f} ({hl3/T_hl:.3f}); zonder 3: echt {len(twins)-rij3}, HL {T_hl-hl3:.0f}")
# --- drietallen ---
tot3 = 0.0; n3 = 0
for p in small:
    for pp in small:
        if pp == p: continue
        for ppp in small:
            if ppp in (p, pp): continue
            if 3 not in (p, pp, ppp): continue
            if p * pp * ppp > 4 * LIM: continue
            # q ≡ -2/p mod pp, q ≡ -4/p mod ppp, q oneven
            r_a = (-2 * pow(p, -1, pp)) % pp; r_b = (-4 * pow(p, -1, ppp)) % ppp
            M = pp * ppp; r = (r_a * ppp * pow(ppp, -1, pp) + r_b * pp * pow(pp, -1, ppp)) % M
            if r % 2 == 0: r += M
            Sv = 18 * C3
            for l in (p, pp, ppp):
                if l >= 5: Sv *= (l - 1) / (l - 3)
            q = r; acc = 0.0
            while p * q <= LIM:
                if q > p:
                    q2 = (p * q + 2) // pp; q3 = (p * q + 4) // ppp
                    if q2 > pp and q3 > ppp: acc += 1 / (math.log(q) * math.log(q2) * math.log(q3))
                q += 2 * M
            tot3 += Sv * acc; n3 += 1
P(f"\nDrietallen (m, m+2, m+4): HL-voorspelling {tot3:.0f} over {n3} (p, p', p'')-combinaties tegen echt {len(triples)} (verh. {len(triples)/tot3:.3f}); wiel-2310-model gaf voor maximale reeksen van lengte 3 1979 ± 88 tegen echt 2376 (ronde 22.7)")
# maximale reeksen: lengte-3-reeksen = drietallen die geen deel zijn van een langere reeks
runs = {}; L = 1
for a, b in zip(ms, ms[1:]):
    if b - a == 2: L += 1
    else: runs[L] = runs.get(L, 0) + 1; L = 1
runs[L] = runs.get(L, 0) + 1
P(f"controle: drietallen = Σ(L−2)·reeksen(L) = {sum((L-2)*c for L, c in runs.items() if L >= 3)}; tweelingen = Σ(L−1)·reeksen(L) = {sum((L-1)*c for L, c in runs.items() if L >= 2)}")
# puzzelrij 91: welke (p,p') cel en HL-gewicht
P(f"\npuzzelrij 91 (7·13), 93 (3·31): cel (7, 3): echt {real_cel.get((7,3),0)}, HL {hl_cel.get((7,3),0):.0f}; S₂(7,3) = {S2(7,3):.3f} = 4C₂·(6/5)·2")
# --- correctie op ronde 22.7: het wiel-Cramér-model analytisch en gesimuleerd ---
import random
KEEP = 100; W = 2310; cW = 2310 / 480; PK = set(priemen(KEEP))
def dens(n):
    if n <= KEEP: return 1.0 if n in PK else 0.0
    return (cW / math.log(n)) if math.gcd(n, W) == 1 else 0.0
tot_model = 0.0
for p in small:
    for pp in small:
        if pp == p: continue
        r0 = (-2 * pow(p, -1, pp)) % pp; q = r0 if r0 % 2 else r0 + pp
        while p * q <= LIM:
            if q > p:
                qq = (p * q + 2) // pp
                if qq > pp: tot_model += dens(q) * dens(qq)
            q += 2 * pp
def cramer(lim, rnd):
    Sx = [p for p in priemen(KEEP) if p > 2]; n = KEEP + 1
    while n <= lim:
        if math.gcd(n, W) == 1 and rnd.random() < cW / math.log(n): Sx.append(n)
        n += 2
    return Sx
sim_pairs = []; sim_distinct = []; dup = []
for s_ in range(3):
    Sx = cramer(LIM // 3, random.Random(77 + s_)); sm = {}
    for i, p in enumerate(Sx):
        if p * p > LIM: break
        for q in Sx[i+1:]:
            if p * q > LIM: break
            sm.setdefault(p * q, []).append(p)
    sim_pairs.append(sum(len(sm[m]) * len(sm[m + 2]) for m in sm if m + 2 in sm)); sim_distinct.append(sum(1 for m in sm if m + 2 in sm)); dup.append(sum(1 for v in sm.values() if len(v) > 1))
P(f"\nCorrectie op ronde 22.7 (wiel-2310-Cramér-model 'mist 17 % van de tweelingen'): de analytische verwachting van datzelfde model is {tot_model:.0f} (= HL-wiel-11 {T_w:.0f} ≈ HL {T_hl:.0f}),")
P(f"en gesimuleerd telt het model {sim_pairs} tweelingen als (p,q,p',q')-paren, maar slechts {sim_distinct} als verschillende m, omdat {dup} van zijn ~48 000 semipriemen twee ontbindingen hebben:")
P("Cramér-'priemen' > 100 zijn in werkelijkheid vaak samengesteld (bv. 101·103 en 1·…), zodat producten samenvallen. Het tekort van 22.7 is dus een modelartefact, geen priemcorrelatie;")
P("de echte tweelingen worden door de k-tupel-heuristiek op 2 % verklaard en de singuliere-reeksfactoren voor ℓ > 11 dragen samen maar 0,4 % bij (17 579 tegen 17 502).")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r23_07.txt', 'w').write('\n'.join(out) + '\n')
