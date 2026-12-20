"""Ronde 31.49: Kolmogorov–Smirnov-raster: verdeling van θ = ½ ln(q/p) per kwartdecade van m als heatmap, vergeleken met het
model 'p exact, q met li-dichtheid' (verwacht aantal per (band, θ-bin) = Σ_p li(q_hi) − li(q_lo)). KS-afstand D per band
tegen de 5 %-grens 1,36/√n (Kolmogorov 1933, Smirnov 1948)."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
EUL = 0.5772156649015329
def li(x):
    if x < 2: return 0.0
    L = math.log(x); s = EUL + math.log(L); t = 1.0
    for n in range(1, 120):
        t *= L / n; s += t / n
        if t / n < 1e-14: break
    return s - 1.045163780117493          # li(x) − li(2): telt priemen vanaf 2
NB = 13; randen = [10 * 10 ** (0.25 * k) for k in range(NB)] + [C.mN + 0.5]
DT = 0.1; TMAX = 0.5 * math.log(C.mN / 9); NT = int(TMAX / DT) + 1
emp = [[0] * NT for _ in range(NB)]; mod = [[0.0] * NT for _ in range(NB)]
for a, b, m, p, q in C.S:
    k = max(i for i in range(NB) if randen[i] <= m); emp[k][int(0.5 * math.log(q / p) / DT)] += 1
oddP = [p for p in C.PR if p * p < C.mN]
for k in range(NB):
    lo, hi = randen[k], randen[k + 1]
    for p in oddP:
        if p * p >= hi: break
        for j in range(NT):
            qa = max(p * math.exp(2 * j * DT), lo / p, p + 1e-9); qb = min(p * math.exp(2 * (j + 1) * DT), hi / p)
            if qb > qa: mod[k][j] += li(qb) - li(qa)
print('band  m-bereik         n   model-n   KS D   5%-grens   D·√n')
Ds = []
for k in range(NB):
    n = sum(emp[k]); mn = sum(mod[k])
    if n == 0: continue
    Fe = Fm = 0.0; D = 0.0
    for j in range(NT):
        Fe += emp[k][j] / n; Fm += mod[k][j] / mn; D = max(D, abs(Fe - Fm))
    Ds.append((k, n, D, 1.358 / math.sqrt(n)))
    print(f'{k:3d}  {randen[k]:7.0f}–{randen[k + 1]:7.0f} {n:5d} {mn:8.1f}  {D:.3f}   {1.358 / math.sqrt(n):.3f}   {D * math.sqrt(n):.2f}')
boven = sum(1 for k, n, D, g in Ds if D > g)
print('banden met D boven de 5 %-grens:', boven, 'van', len(Ds), '; grootste D·√n =', round(max(D * math.sqrt(n) for k, n, D, g in Ds), 2))
# grove "decade"-toets: alles samen
n = len(C.S); Fe = Fm = 0.0; D = 0.0; tot_e = [sum(emp[k][j] for k in range(NB)) for j in range(NT)]; tot_m = [sum(mod[k][j] for k in range(NB)) for j in range(NT)]
for j in range(NT): Fe += tot_e[j] / n; Fm += tot_m[j] / sum(tot_m); D = max(D, abs(Fe - Fm))
print('alle 3000 samen: D =', round(D, 4), ' grens', round(1.358 / math.sqrt(n), 4), ' model-totaal', round(sum(tot_m), 1))
BL = (31, 119, 180); RO = (214, 39, 40)
def kleur_h(t):                                   # 0 → wit, 1 → donkerblauw
    return (int(255 - 224 * t), int(255 - 136 * t), int(255 - 75 * t))
def teken(v, r):
    fijn = v.y1 - v.y0 < 2
    if not fijn:                                   # heatmap: rij k (y = k..k+1), kolom j (x = θ); kleur = empirische dichtheid per band, zwarte stip = model-maximum
        for k in range(NB):
            n = sum(emp[k]); mx = max(emp[k]) if n else 1
            for j in range(NT):
                if emp[k][j]: v.vak(j * DT, k, DT, 1, kleur_h(emp[k][j] / mx))
            mn = sum(mod[k])
            if mn:
                for j in range(NT):               # modelprofiel als dunne lijn in de rij
                    y0 = k + 0.9 * mod[k][j] / max(mod[k]); y1 = k + 0.9 * mod[k][j + 1] / max(mod[k]) if j + 1 < NT else y0
                    v.lijn(j * DT + DT / 2, y0, (j + 1) * DT + DT / 2, y1, RO)
            v.lijn(0, k, TMAX, k, C.WIT)
            v.lijn(0.5 * math.log(randen[k + 1] / 9), k, 0.5 * math.log(randen[k + 1] / 9), k + 1, C.ZWART)  # θ_max van de band
        v.tekst(0.05, NB - 0.1, 0, C.ZWART, 2); v.tekst(TMAX - 0.3, NB - 0.1, int(TMAX), C.ZWART, 2)
    else:                                          # één band: empirische CDF (blauw) tegen model-CDF (rood), D als zwart streepje
        k = 11; n = sum(emp[k]); mn = sum(mod[k]); Fe = Fm = 0.0; best = (0, 0, 0, 0)
        for yy in (0, .25, .5, .75, 1): v.lijn(0, yy, TMAX, yy, C.RASTER)
        for j in range(NT):
            fe2 = Fe + emp[k][j] / n; fm2 = Fm + mod[k][j] / mn
            v.lijn(j * DT, Fe, (j + 1) * DT, Fe, BL); v.lijn((j + 1) * DT, Fe, (j + 1) * DT, fe2, BL)
            v.lijn(j * DT, Fm, (j + 1) * DT, fm2, RO)
            if abs(fe2 - fm2) > abs(best[2] - best[3]): best = ((j + 1) * DT, 0, fe2, fm2)
            Fe, Fm = fe2, fm2
        for d in (-1, 0, 1): v.lijn(best[0] + d * 0.004, best[2], best[0] + d * 0.004, best[3], C.ZWART)
        v.tekst(0.05, 0.98, k, C.ZWART, 2)
v = C.View(0, TMAX, 0, NB, W=900, H=650); teken(v, 1); v.kader(0, TMAX, 11, 12); v.save(C.OUT + '3149_ks_raster_uit.png')
v2 = C.View(-0.02, TMAX, -0.02, 1.02, W=900, H=600); teken(v2, 3); v2.save(C.OUT + '3149_ks_raster_in.png')
print('klaar', round(time.time() - T0, 2), 's')
