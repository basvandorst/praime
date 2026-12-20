"""Ronde 22, idee 8: tweelingfamilies (m, m+2) = (pq, p'q') als priemconstellaties. (p+Δp)(q+Δq) − pq = 2 ⇒ q = (2 − ΔpΔq − pΔq)/Δp: per (Δp, Δq) een lineaire
familie; aantal tweelingen ≤ 3·10⁵ per familie, aandeel, en Hardy–Littlewood-verwachting voor de constellatie (p, p+Δp, q, q+Δq) (bekende heuristiek, hier toegepast)."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r19_common import semipriemen
from r14_common import priemen, zeef
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000
S = semipriemen(LIM); idx = {m: (p, q) for m, p, q in S}
tw = [(m, idx[m], idx[m + 2]) for m, p, q in S if (m + 2) in idx]
P(f"oneven semipriemen ≤ {LIM}: {len(S)}; tweelingen (m, m+2): {len(tw)}")
fam = {}
for m, (p, q), (p2, q2) in tw:
    k = (p2 - p, q2 - q); fam.setdefault(k, []).append((p, q))
P(f"verschillende (Δp, Δq) = (p'−p, q'−q): {len(fam)}; Δp = 0 of Δq = 0 komt {sum(1 for k in fam if 0 in k)} keer voor (onmogelijk: q·Δp = 2 resp. p·Δq = 2)")
fams = sorted(fam.items(), key=lambda kv: -len(kv[1]))
tot = len(tw); cum = 0; n90 = None; n50 = None
for i, (k, l) in enumerate(fams):
    cum += len(l)
    if n50 is None and cum >= 0.5 * tot: n50 = i + 1
    if n90 is None and cum >= 0.9 * tot: n90 = i + 1
P(f"families nodig voor 50 % van de tweelingen: {n50}; voor 90 %: {n90}; families met |Δp|, |Δq| ≤ 30: {sum(1 for k in fam if abs(k[0]) <= 30 and abs(k[1]) <= 30)} met samen {sum(len(l) for k, l in fam.items() if abs(k[0]) <= 30 and abs(k[1]) <= 30)} tweelingen ({sum(len(l) for k, l in fam.items() if abs(k[0]) <= 30 and abs(k[1]) <= 30)/tot:.3f})")
P("grootste families: de meeste tweelingen hebben p klein en Δq groot (3·q, 5·q' met q' = (3q+2)/5 …): families met kleine |Δq| zijn de 'constellaties' van vier priemen dicht bij elkaar in (p, q).")
# HL-verwachting voor een familie: forms in t. p doorloopt de oneven getallen met Δp | 2 − p·Δq  (q geheel). Schrijf p = M t + r.
PR = zeef(LIM)
def hl_verwachting(dp, dq, lim=LIM, LMAX=300):
    """Verwacht aantal t met p, p+dp, q, q+dq alle priem (> 2), p < q, p+dp < q+dq, p·q ≤ lim (en (p+dp)(q+dq) = pq + 2 automatisch)."""
    g = abs(dp)
    # residuen r mod 2g (p oneven) met 2 − r·dq ≡ 0 mod g
    res = [r for r in range(1, 2 * g, 2) if (2 - r * dq) % g == 0]
    if not res: return 0.0, 0, []
    M = 2 * g; E = 0.0; ncand = 0
    for r in res:
        # vormen in t: p = M t + r; p2 = p + dp; q = (2 − dp dq − p dq)/dp = A t + B; q2 = q + dq
        A = -(M * dq) // dp; B = (2 - dp * dq - r * dq) // dp
        forms = [(M, r), (M, r + dp), (A, B), (A, B + dq)]
        # singuliere reeks: ∏_ℓ (1 − ω(ℓ)/ℓ)/(1 − 1/ℓ)^4, ω(ℓ) = #t mod ℓ met ∏ vormen ≡ 0
        C = 1.0
        for l in priemen(LMAX):
            w = sum(1 for t in range(l) if any((a * t + b) % l == 0 for a, b in forms))
            C *= (1 - w / l) / (1 - 1 / l) ** 4
        # som over t
        t = 0
        while True:
            p = M * t + r; q = A * t + B
            if p < 3 or q < 3: 
                if (A < 0 and q < 3): break
                t += 1; 
                if M * t + r > lim: break
                continue
            if p * q > lim and A >= 0: break
            if p * q > lim and A < 0:
                t += 1
                if A * t + B < 3: break
                continue
            p2, q2 = p + dp, q + dq
            if p < q and p2 < q2 and p2 >= 3 and q2 >= 3:
                E += C / (math.log(p) * math.log(p2) * math.log(q) * math.log(q2)); ncand += 1
            t += 1
            if M * t + r > lim: break
    return E, ncand, res
P(f"\n{'(Δp,Δq)':>12s} {'aantal':>7s} {'aandeel':>8s} {'cum':>6s} | {'HL-verw.':>9s} {'echt/HL':>8s} {'voorbeeld (p,q)→(p+Δp,q+Δq)':>34s}  familie q = (αp+β)/γ")
cum = 0
for k, l in fams[:14] + [kv for kv in fams if kv[0] in ((4, -6), (-4, 6), (2, -2), (-2, 2), (2, -4), (-2, 4)) and kv not in fams[:14]]:
    dp, dq = k; cum_share = sum(len(v) for kk, v in fams[:fams.index((k, l)) + 1]) / tot
    E, nc, res = hl_verwachting(dp, dq)
    p, q = min(l)
    P(f"{str(k):>12s} {len(l):7d} {len(l)/tot:8.4f} {cum_share:6.3f} | {E:9.1f} {len(l)/E if E else float('nan'):8.2f} {f'({p},{q})→({p+dp},{q+dq})':>34s}  q = ({-dq}·p + {2-dp*dq})/{dp}")
P("  HL-verwachting: ∏_{ℓ≤300} (1−ω(ℓ)/ℓ)/(1−1/ℓ)⁴ · Σ_t 1/(ln p ln p' ln q ln q') over de toegestane restklassen van p (Hardy–Littlewood k-tupel-heuristiek, 1923); geen vrije parameter.")
# families met |Δ| klein: wat zijn de dichtste constellaties
P("\nfamilies met |Δp| + |Δq| ≤ 12 (vier priemen dicht bij elkaar), aantal en HL:")
small = sorted([(k, l) for k, l in fam.items() if abs(k[0]) + abs(k[1]) <= 12], key=lambda kv: -len(kv[1]))
for k, l in small:
    E, nc, res = hl_verwachting(*k)
    P(f"  {str(k):>10s}: {len(l):4d}  HL {E:6.1f}  verh. {len(l)/E if E else float('nan'):5.2f}   eerste {min(l)}")
P(f"  samen {sum(len(l) for k, l in small)} van {tot} ({sum(len(l) for k, l in small)/tot:.4f}): dichte constellaties zijn zeldzaam; de massa zit in Δq ~ q (p klein, p' ≠ p).")
# totaaltoets: alle even (Δp, Δq) met |Δ| ≤ 30 — som van HL-verwachtingen tegen het echte aantal
Etot = 0.0; nfam = 0
for dp in range(-30, 31, 2):
    for dq in range(-30, 31, 2):
        if dp == 0 or dq == 0: continue
        E, nc, res = hl_verwachting(dp, dq); Etot += E; nfam += 1 if E > 0 else 0
echt30 = sum(len(l) for k, l in fam.items() if abs(k[0]) <= 30 and abs(k[1]) <= 30)
P(f"\ntotaaltoets |Δp|, |Δq| ≤ 30: {echt30} tweelingen in {sum(1 for k in fam if abs(k[0]) <= 30 and abs(k[1]) <= 30)} families, tegen HL-som {Etot:.1f} over {nfam} mogelijke families (verh. {echt30/Etot:.2f})")
# verdeling van Δp
dps = {}
for k, l in fam.items(): dps[k[0]] = dps.get(k[0], 0) + len(l)
P("\nΔp = p' − p, de 10 vaakste: " + ', '.join(f"{d:+d}: {c}" for d, c in sorted(dps.items(), key=lambda kv: -kv[1])[:10]))
P("  (Δp = ±2 en ±4 domineren: de ene van m, m+2 is 3·q of 5·q en de andere heeft een iets grotere kleinste priem)")
# puzzelrij 91
P("\npuzzelrij 91 = 7·13, 93 = 3·31: (Δp, Δq) = (−4, +18), familie q = (−18·p + 74)/(−4) = (9p − 37)/2: p = 7 → q = 13 ✓; aantal in deze familie: " + str(len(fam.get((-4, 18), []))) + f"; HL {hl_verwachting(-4, 18)[0]:.1f}")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r22_08.txt', 'w').write('\n'.join(out) + '\n')
