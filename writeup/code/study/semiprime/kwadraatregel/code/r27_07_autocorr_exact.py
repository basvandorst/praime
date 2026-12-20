"""Ronde 27, idee 7: exacte autocorrelatie-identiteit voor het veld (alle paren oneven priemen 3 ≤ p < q ≤ 997).
Verschuiving (Δa, Δb) ↔ (Δp, Δq) = (Δa − Δb, Δa + Δb). Stelling: het aantal stippenparen met verschuiving (Δa, Δb) is
   A(Δp, Δq) = #{(t, s) : t, t+Δp, s, s+Δq priem in [3, 997], t < s, t + Δp < s + Δq}
en het 'productmodel' N(Δp)·N(Δq) (N(h) = aantal priemparen (t, t+h) in [3, 997]) telt alle (t, s) zonder de ordeningsvoorwaarde;
het verschil is uitsluitend de ordening p < q (randeffect van de driehoek), geen veldeigenschap. Alle |Δa|, |Δb| ≤ 12 exact gecontroleerd."""
import json, collections, time, math, os
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
D = json.load(open('results/lijst_13861.json'))['rows']
S = {(r[0], r[1]) for r in D}
PR = sorted({r[3] for r in D} | {r[4] for r in D}); PS = set(PR)
assert len(PR) == 167 and len(S) == 13861
R = 12
# directe telling per verschuiving (één richting: Δa > 0 of Δa = 0, Δb > 0)
direct = collections.Counter()
for (a, b) in S:
    for da in range(0, R + 1):
        for db in range(-R, R + 1):
            if da == 0 and db <= 0: continue
            if (a + da, b + db) in S: direct[(da, db)] += 1
def N(h):
    """aantal priemparen (t, t+h) met t, t+h in [3, 997]"""
    if h == 0: return len(PR)
    return sum(1 for t in PR if t + h in PS) if h > 0 else sum(1 for t in PR if t + h in PS)
def A_exact(dp, dq):
    """#{(t,s): t,t+dp,s,s+dq priem; t < s; t+dp < s+dq}"""
    T = [t for t in PR if t + dp in PS]; Sx = [s for s in PR if s + dq in PS]
    n = 0
    for t in T:
        lo = max(t, t + dp - dq)   # s > t en s > t + dp − dq
        n += sum(1 for s in Sx if s > lo)
    return n
P("# Ronde 27 idee 7: exacte autocorrelatie van het veld (13 861 stippen, priemen 3..997) tegen de identiteit A(Δp,Δq) = #{(t,s): t,t+Δp,s,s+Δq priem, t<s, t+Δp<s+Δq}")
P("# en tegen het productmodel N(Δp)·N(Δq); (Δp,Δq) = (Δa−Δb, Δa+Δb); een paar stippen wordt één keer geteld (Δa>0 of Δa=0,Δb>0)")
fouten = 0; tot = 0; rows = []
for (da, db), v in sorted(direct.items()):
    dp, dq = da - db, da + db
    ex = A_exact(dp, dq); prod = N(dp) * N(dq)
    if ex != v: fouten += 1
    tot += 1
    rows.append((da, db, dp, dq, v, ex, prod))
P(f"\nalle {tot} verschuivingen met |Δa|,|Δb| ≤ 12 en ≥ 1 paar: exact-identiteit klopt bij {tot - fouten}/{tot} (fouten: {fouten})")
P("\ntop-20 verschuivingen: direct geteld / identiteit / product N(Δp)·N(Δq) / verhouding direct÷product / aard van de correctie")
P(f"  {'Δa':>3} {'Δb':>3} | {'Δp':>3} {'Δq':>3} | {'direct':>6} {'exact':>6} {'product':>7} {'verh':>6}  correctie")
for da, db, dp, dq, v, ex, prod in sorted(rows, key=lambda r: -r[4])[:20]:
    if dp == 0 and dq == 0: aard = ''
    elif dq == 0: aard = 'Δq = 0: s loopt over alle priemen, t<s en t+Δp<s ⇒ ≈ helft + randen'
    elif dp == 0: aard = 'Δp = 0: t loopt over alle priemen, t<s ⇒ ≈ helft'
    elif dp == dq: aard = 'Δp = Δq: paren van paren, t<s ⇒ precies C(N,2)·… (helft van N²−N)'
    else: aard = 'gemengd: ordening t<s en t+Δp<s+Δq'
    P(f"  {da:>3} {db:>3} | {dp:>3} {dq:>3} | {v:>6} {ex:>6} {prod:>7} {v/prod:>6.3f}  {aard}")
# de helft-regel: voor Δp = Δq = h ≠ 0 geldt A = N(h)(N(h)−1)/2; voor Δp = −Δq idem met N(h)N(−h) = N(h)² maar ordening t<s en t+h<s−h
P("\nexacte gevallen: Δp = Δq = h (zuivere Δa-verschuiving, Δb = 0): A = C(N(h), 2) = N(N−1)/2:")
for h in (2, 4, 6, 8, 10, 12):
    da, db = h, 0; v = direct.get((da, db), 0); n = N(h)
    P(f"  h = {h:>2}: direct {v:>5}, N(h) = {n:>3}, N(N−1)/2 = {n*(n-1)//2:>5}  {'✓' if v == n*(n-1)//2 else '✗'}")
P("zuivere Δb-verschuiving (Δp = −Δq = −h, dus Δa = 0, Δb = h): A = #{(t,s): t−h, t, s, s+h priem, t < s}:")
for h in (1, 2, 3, 4, 5, 6):
    da, db = 0, h; v = direct.get((da, db), 0); dp, dq = -h, h
    T = [t for t in PR if t - h in PS]; Sx = [s for s in PR if s + h in PS]
    ex = sum(1 for t in T for s in Sx if s > t)
    P(f"  Δb = {h}: direct {v:>5}, N(−{h})·N({h}) = {N(-h)*N(h):>5}, met ordening t<s: {ex:>5}  {'✓' if v == ex else '✗'}  (verh. {v/(N(-h)*N(h)) if N(h) else float('nan'):.3f})")
# herleiding van de '0–4 %' van 18.4: gemengde verschuivingen vs paren(Δp,0)·paren(0,Δq)/N_stippen
P("\nherleiding 18.4: gemengde verschuivingen tegen de referentie paren(Δp,0)·paren(0,Δq)/13861 en tegen de exacte identiteit")
mixed = sorted([r for r in rows if r[2] != 0 and r[3] != 0 and abs(r[2]) != abs(r[3])], key=lambda r: -r[4])[:10]
def paren_as(dp, dq):
    # stippenparen met verschuiving (Δp,Δq) in dezelfde richtingsconventie als de directe telling
    da, db = (dp + dq) // 2, (dq - dp) // 2
    if da > 0 or (da == 0 and db > 0): return direct.get((da, db), 0)
    return direct.get((-da, -db), 0)
for da, db, dp, dq, v, ex, prod in mixed:
    ref = paren_as(dp, 0) * paren_as(0, dq) / 13861
    P(f"  (Δa,Δb) = ({da},{db}) ↔ (Δp,Δq) = ({dp},{dq}): direct {v}, identiteit {ex}, 18.4-referentie {ref:.0f} (verh. {v/ref:.3f}), product N·N {prod} (verh. {v/prod:.3f})")
P("\nLezing: de identiteit is exact (0 fouten op alle verschuivingen tot 12). Het productmodel N(Δp)·N(Δq) overschat met precies de ordeningsvoorwaarde:")
P("voor Δp = Δq = h is A = N(N−1)/2 (de helft min de diagonaal), voor zuivere Δb-verschuivingen ongeveer de helft, en voor gemengde verschuivingen is de correctie de")
P("telling van (t,s) met s > max(t, t + Δp − Δq) — een randeffect van de driehoek p < q, geen correlatie in het veld. De '0–4 %' van 18.4 is dus géén afwijking van")
P("onafhankelijkheid maar het verschil tussen twee verschillende normeringen (paren(Δp,0)·paren(0,Δq)/N verwerkt de ordening al grotendeels). Bekende theorie: geen; het is een telidentiteit.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r27_07.txt', 'w').write('\n'.join(out) + '\n')
