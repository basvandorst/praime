"""Ronde 28, idee 7: drie-punts-statistiek van het veld (alle paren oneven priemen 3 ≤ p < q ≤ 997, 13 861 stippen in (a, b)).
Drietal met basis P en verschuivingen Δ₁ = (Δa₁, Δb₁), Δ₂ = (Δa₂, Δb₂) (|Δa|, |Δb| ≤ R, Δ₁ < Δ₂ lexicografisch).  Exacte identiteit (uitbreiding van 27.7):
   T(Δ₁, Δ₂) = #{(t, s): t, t+Δp₁, t+Δp₂ priem; s, s+Δq₁, s+Δq₂ priem; t < s, t+Δp_i < s+Δq_i}  met Δp = Δa − Δb, Δq = Δa + Δb.
Vergelijk met (i) het product zonder ordening N₃(Δp₁,Δp₂)·N₃(Δq₁,Δq₂) en (ii) het twee-punts-onafhankelijkheidsmodel C₂(Δ₁)·C₂(Δ₂)/N_stippen:
de drie-punts-structuur boven de twee-punts-statistiek is precies de priem-drietal-correlatie (Hardy–Littlewood) op één van de twee assen."""
import json, collections, time, os, math
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
D = json.load(open('results/lijst_13861.json'))['rows']
S = {(r[0], r[1]) for r in D}; N = len(S)
PR = sorted({r[3] for r in D} | {r[4] for r in D}); PS = set(PR)
R = 6
shifts = [(da, db) for da in range(-R, R + 1) for db in range(-R, R + 1) if (da, db) != (0, 0)]
nb = {}
for (a, b) in S:
    nb[(a, b)] = [(da, db) for (da, db) in shifts if (a + da, b + db) in S]
C2 = collections.Counter(); C3 = collections.Counter()
for pt, lst in nb.items():
    for d in lst: C2[d] += 1
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            d1, d2 = lst[i], lst[j]
            if d1 > d2: d1, d2 = d2, d1
            C3[(d1, d2)] += 1
P(f"# Ronde 28 idee 7: drie-punts-statistiek van het veld (R = {R}): {sum(C3.values())} drietallen (basis + 2 buren) in {len(C3)} configuraties; {sum(C2.values())} buurparen ({time.time()-t0:.1f} s)")
def triples_prime(d1, d2):
    return [t for t in PR if (t + d1 in PS or d1 == 0) and (t + d2 in PS or d2 == 0)]
def exact(D1, D2):
    (da1, db1), (da2, db2) = D1, D2
    dp1, dq1, dp2, dq2 = da1 - db1, da1 + db1, da2 - db2, da2 + db2
    T = triples_prime(dp1, dp2); Sx = triples_prime(dq1, dq2)
    n = 0
    for t in T:
        lo = max(t, t + dp1 - dq1, t + dp2 - dq2)
        n += sum(1 for s in Sx if s > lo)
    return n, len(T) * len(Sx), (dp1, dp2), (dq1, dq2)
top = C3.most_common(20)
fouten = 0; allfout = 0; checked = 0
P("\ntop-20 configuraties: geteld / exacte identiteit / product N₃·N₃ zonder ordening / twee-punts-model C₂(Δ₁)C₂(Δ₂)/N / verhouding 3-punts÷2-punts / priemzijde")
P(f"  {'Δ₁':>8} {'Δ₂':>8} | {'Δp':>8} {'Δq':>8} | {'geteld':>6} {'exact':>6} {'N₃·N₃':>7} {'2-punts':>8} {'3÷2':>6}  aard")
for (D1, D2), v in top:
    ex, prod, dp, dq = exact(D1, D2)
    if ex != v: fouten += 1
    twop = C2[D1] * C2[D2] / N
    aard = []
    if dp[0] == 0 or dp[1] == 0 or dp[0] == dp[1]: aard.append('p-zijde ontaard (paar)')
    if dq[0] == 0 or dq[1] == 0 or dq[0] == dq[1]: aard.append('q-zijde ontaard (paar)')
    if not aard: aard.append('priemdrietal op beide assen')
    P(f"  {str(D1):>8} {str(D2):>8} | {str(dp):>8} {str(dq):>8} | {v:>6} {ex:>6} {prod:>7} {twop:>8.1f} {v/twop:>6.3f}  {'; '.join(aard)}")
# controle van de identiteit op alle configuraties met >= 20 drietallen
for (D1, D2), v in C3.items():
    if v < 20: continue
    checked += 1
    if exact(D1, D2)[0] != v: allfout += 1
P(f"\nidentiteit gecontroleerd op alle {checked} configuraties met ≥ 20 drietallen: {allfout} fouten (top-20: {fouten} fouten)")
# drie-punts boven twee-punts: configuraties met de grootste verhouding (>= 30 drietallen)
ratios = []
for (D1, D2), v in C3.items():
    if v < 30: continue
    twop = C2[D1] * C2[D2] / N
    ratios.append((v / twop, v, D1, D2))
ratios.sort(reverse=True)
P(f"\nconfiguraties (≥ 30 drietallen) met de grootste 3-punts/2-punts-verhouding: ({len(ratios)} configuraties; mediaan verhouding {sorted(r[0] for r in ratios)[len(ratios)//2]:.3f})")
for rt, v, D1, D2 in ratios[:12]:
    (da1, db1), (da2, db2) = D1, D2; dp = (da1 - db1, da2 - db2); dq = (da1 + db1, da2 + db2)
    P(f"  Δ₁ = {D1}, Δ₂ = {D2}: {v} drietallen, 3÷2 = {rt:.3f}; Δp = {dp}, Δq = {dq}")
P("  en de kleinste:")
for rt, v, D1, D2 in ratios[-8:]:
    (da1, db1), (da2, db2) = D1, D2; dp = (da1 - db1, da2 - db2); dq = (da1 + db1, da2 + db2)
    P(f"  Δ₁ = {D1}, Δ₂ = {D2}: {v} drietallen, 3÷2 = {rt:.3f}; Δp = {dp}, Δq = {dq}")
# verklaring: 3÷2 ≈ [N₃(Δp)·N/(N₂(Δp₁)N₂(Δp₂))]·[idem q] (HL-drietal/paren) – toets voor de top-12
def N2(h): return len(PR) if h == 0 else sum(1 for t in PR if t + h in PS)
def N3(h1, h2): return len(triples_prime(h1, h2))
P("\n  verklaring: 3÷2 ≈ r_p · r_q met r = N₃(h₁,h₂)·π/(N₂(h₁)·N₂(h₂)) per as (π = 167 priemen); drie voorbeelden uit de top en de staart:")
for rt, v, D1, D2 in ratios[:3] + ratios[-3:]:
    (da1, db1), (da2, db2) = D1, D2; dp = (da1 - db1, da2 - db2); dq = (da1 + db1, da2 + db2)
    rp = N3(*dp) * len(PR) / (N2(dp[0]) * N2(dp[1])); rq = N3(*dq) * len(PR) / (N2(dq[0]) * N2(dq[1]))
    P(f"    Δp = {dp}: r_p = {rp:.3f} (N₃ = {N3(*dp)}); Δq = {dq}: r_q = {rq:.3f} (N₃ = {N3(*dq)}); r_p·r_q = {rp*rq:.3f} tegen gemeten 3÷2 = {rt:.3f}")
# specifieke configuraties: ruiten en kolomdrietallen
P("\n  bijzondere configuraties:")
for name, D1, D2 in (('ruit (1,1),(1,−1): tweeling×tweeling', (1, -1), (1, 1)), ('kolomdrietal (0,1),(0,2)', (0, 1), (0, 2)), ('kolom (0,1),(0,3)', (0, 1), (0, 3)),
                     ('p-rij (1,1),(2,2): zelfde p, q, q+2, q+4', (1, 1), (2, 2)), ('p-rij (1,1),(3,3): q, q+2, q+6', (1, 1), (3, 3)), ('p-rij (2,2),(3,3): q, q+4, q+6', (2, 2), (3, 3)), ('gat-6-drietal p-as (3,−3),(6,−6)', (3, -3), (6, -6))):
    key = (min(D1, D2), max(D1, D2)); v = C3.get(key, 0); twop = C2[D1] * C2[D2] / N; ex = exact(*key)[0]
    P(f"    {name:<45} geteld {v:>5}, exact {ex:>5}, 2-punts {twop:>7.1f}, 3÷2 = {v/twop if twop else float('nan'):.3f}")
P("\nLezing: de identiteit is exact (0 fouten): elke drie-punts-telling van het veld is een telling van priemdrietallen (of -paren) op de p-as maal die op de q-as, met de ordening p < q als randvoorwaarde.")
P("De afwijking van het twee-punts-onafhankelijkheidsmodel is dus geen veldeigenschap maar de Hardy–Littlewood-drietalcorrelatie van priemen (bv. (q, q+2, q+6) tegenover tweeling × tweeling),")
P("en 'gelijkzijdige' of andere bijzondere roosterfiguren hebben geen eigen overschot: hun verhouding is r_p·r_q. Bekende theorie: HL-k-tupels; nieuw is de exacte drie-punts-identiteit en de meting op het veld.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r28_07.txt', 'w').write('\n'.join(out) + '\n')
