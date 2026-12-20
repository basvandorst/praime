"""Ronde 18, idee 4: 2D-autocorrelatie van het stippenveld (a,b): aantal paren stippen per verschuiving (Δa, Δb), |Δ| <= 12.
Vertaling: Δp = Δa − Δb, Δq = Δa + Δb. Verwachting uit het plan: (3,3)/(3,−3) ↔ priemgat 6 het sterkst."""
import json, collections, time, math
t0 = time.time()
D = json.load(open('results/lijst_13861.json'))['rows']
S = {(r[0], r[1]) for r in D}
R = 12
C = collections.Counter()
for (a, b) in S:
    for da in range(-R, R + 1):
        for db in range(-R, R + 1):
            if (da, db) != (0, 0) and (a + da, b + db) in S: C[(da, db)] += 1
# elke paar twee keer geteld (±Δ); rapporteer Δa > 0 of (Δa == 0, Δb > 0)
half = {k: v for k, v in C.items() if k[0] > 0 or (k[0] == 0 and k[1] > 0)}
top = sorted(half.items(), key=lambda kv: -kv[1])[:15]
# onafhankelijke controle: tel priemgatparen direct. (Δp, Δq) = (Δa−Δb, Δa+Δb); aantal paren = #{(p,q),(p+Δp,q+Δq)} beide in het veld
P = sorted({r[3] for r in D} | {r[4] for r in D}); PS = set(P)
def gatparen(dp, dq):
    n = 0
    for r in D:
        p2, q2 = r[3] + dp, r[4] + dq
        if p2 in PS and q2 in PS and p2 < q2: n += 1
    return n
out = ['Ronde 18, idee 4: 2D-autocorrelatie van het veld (13 861 stippen), |Δa|,|Δb| ≤ 12; (Δp,Δq) = (Δa−Δb, Δa+Δb)',
       'top-15 verschuivingen (één richting geteld):']
out.append('  %6s %6s | %5s %5s | %6s  %s' % ('Δa', 'Δb', 'Δp', 'Δq', 'paren', 'controle via priemgaten'))
for (da, db), v in top:
    dp, dq = da - db, da + db
    ctrl = gatparen(dp, dq) if dp >= 0 else gatparen(-dp, -dq)
    out.append('  %6d %6d | %5d %5d | %6d  %6d' % (da, db, dp, dq, v, ctrl))
# verwachting toetsen
def tel(da, db): return C.get((da, db), 0)
out.append('')
out.append('toets plan: (3,3) ↔ (Δp,Δq) = (0,6): %d paren; (3,−3) ↔ (6,0): %d paren; ruiten (1,1) ↔ (0,2): %d, (1,−1) ↔ (2,0): %d'
           % (tel(3, 3), tel(3, -3), tel(1, 1), tel(1, -1)))
# theorie: paren met vaste Δp, Δq ~ #stippen × (kans dat p+Δp priem) × (kans q+Δq priem) × HL-correlatiefactoren;
# verhouding tussen gaten: gat 6 : gat 2 : gat 4 ≈ 2 : 1 : 1 (singuliere reeks), gat 12 ≈ 2, gat 30 ≈ 8/3
for g in (2, 4, 6, 8, 10, 12, 14, 18, 24):
    pass
# priemgat-tellingen in de priemen < 1000 (één as)
gaps = collections.Counter(P[i + 1] - P[i] for i in range(len(P) - 1))
gapsall = collections.Counter(q - p for i, p in enumerate(P) for q in P[i + 1:] if q - p <= 24)
out.append('aantal priemparen (p, p+g) met p,q < 1000 (niet per se opeenvolgend): ' + ', '.join('g=%d: %d' % (g, gapsall[g]) for g in (2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24)))
out.append('verhouding gat 6 / gat 2 = %.2f, gat 12 / gat 2 = %.2f, gat 18 / gat 2 = %.2f (HL: 2, 2, 2); gat 10 / gat 2 = %.2f (HL 4/3)'
           % (gapsall[6] / gapsall[2], gapsall[12] / gapsall[2], gapsall[18] / gapsall[2], gapsall[10] / gapsall[2]))
# autocorrelatie-waarde (Δa,Δb) als product van de twee gattellingen? toets: paren(Δp,Δq) ≈ paren_p(Δp)·paren_q(Δq)/#priemen?
out.append('')
out.append('gemengde verschuivingen (Δp en Δq beide ≠ 0), top-10, met onafhankelijkheidsreferentie paren(Δp,0)·paren(0,Δq)/N:')
mixed = sorted(((v, k) for k, v in half.items() if (k[0] - k[1]) != 0 and (k[0] + k[1]) != 0), reverse=True)[:10]
# onafhankelijkheidsreferentie: E = Σ_(p,q) stippen P(p+Δp priem)·P(q+Δq priem) ≈ paren(Δp,0)·paren(0,Δq)/N_stippen
for v, (da, db) in mixed:
    dp, dq = da - db, da + db
    ax1 = C.get(((dp) // 2, -(dp) // 2) if dp > 0 else ((-dp) // 2, (dp) // 2), 0)  # (Δp,0) → (Δa,Δb) = (Δp/2, −Δp/2)
    ax2 = C.get(((abs(dq)) // 2, (abs(dq)) // 2), 0)                                   # (0,Δq) → (Δq/2, Δq/2)
    pred = ax1 * ax2 / len(S)
    out.append('  (Δa,Δb) = (%d,%d) ↔ (Δp,Δq) = (%d,%d): gemeten %d, paren(Δp,0)·paren(0,Δq)/N = %.0f, verhouding %.2f' % (da, db, dp, dq, v, pred, v / pred if pred else float('nan')))
out.append('rekentijd %.1f s' % (time.time() - t0))
open('results/r18_04.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
