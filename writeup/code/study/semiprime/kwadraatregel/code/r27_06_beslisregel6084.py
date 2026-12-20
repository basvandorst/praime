"""Ronde 27, idee 6: beslisregel voor willekeurige semipriemen van 60–84 cijfers.
Model: verdeling van de kleinste priem p (half-discreet, li-gewichten, als 25.4/26.5); Python-ECM-kosten per kromme gemeten (code/r26_ecm.py) op 60–84 cijfers;
slaagkans per kromme uit Dickman: P₁(p,B1,B2) = ρ(ln(p/12)/ln B1) + ∫_{B1}^{B2} ρ((ln(p/12) − ln t)/ln B1) dt/(t ln t) (Suyama-torsie 12), geijkt op de gemeten
krommen van 26.4 (κ); p−1 idem op (p−1)/2 met B1 = 2000, B2 = 10⁵. SIQS-terugval = siqs_v2 (26.2): 60: 3,6 s, 66: 10,7 s, 72: 48,2 s, 78: 228 s, 84: 997 s.
Zoek per lengte de ladder (p−1, ECM-trappen (B1, krommen)) met kleinste E[t] over de p-verdeling (gretig), vergelijk met 'altijd SIQS' en geef de
meerkosten voor gebalanceerde (RSA-)getallen, waar de ladder niets vindt."""
import sys, os, math, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import r26_ecm as E
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
# --- Dickman ρ(u), tabel met stap 0,01 via ρ(u) = (1/u)∫_{u−1}^{u} ρ(t)dt (trapezium, iteratief) ---
H = 0.005; NU = int(12 / H) + 1
rho = [1.0] * NU
for i in range(int(1 / H) + 1, NU):
    u = i * H
    # ρ(u) = (1/u) ∫_{u-1}^{u} ρ(t) dt ; trapezium op het rooster
    j0 = i - int(1 / H); s = 0.5 * (rho[j0] + rho[i - 1]) + sum(rho[j0 + 1:i - 1])
    # impliciet: ρ(u) komt zelf in het laatste interval voor; benader met ρ(u-H) (fout O(H²))
    s_full = s * H + 0.5 * H * (rho[i - 1] + rho[i - 1])  # laatste stukje [u−H, u] met ρ(u)≈ρ(u−H)
    rho[i] = s_full / u
def dick(u):
    if u <= 1: return 1.0
    if u >= 12: return 0.0
    i = int(u / H); f = u / H - i
    return rho[i] * (1 - f) + rho[min(i + 1, NU - 1)] * f
def P_curve(p, B1, B2, torsie=12):
    n = p / torsie
    if n <= B1: return 1.0
    lB = math.log(B1); ln_n = math.log(n)
    s1 = dick(ln_n / lB)
    # stage 2: ∫_{B1}^{B2} ρ((ln n − ln t)/ln B1) dt/(t ln t) = ∫_{ln B1}^{ln B2} ρ((ln n − v)/lB) dv/v
    a, b = lB, math.log(B2); K = 40; dv = (b - a) / K; s2 = 0.0
    for k in range(K):
        v = a + (k + 0.5) * dv; s2 += dick((ln_n - v) / lB) / v * dv
    return min(1.0, s1 + s2)
# --- ijking op 26.4: gemeten krommen (p, B1, B2 = 50 B1): gemiddelde krommen tot vondst ---
meting = [(1e10, 300, [26, 12, 31, 3, 6, 10]), (1e12, 1000, [3, 5, 12, 8, 6, 1]), (1e14, 3000, [41, 20, 8, 11, 34, 7])]
P("# Ronde 27 idee 6: beslisregel 60–84 cijfers — Dickman-model voor ECM/p−1 geijkt op 26.4, Python-kosten per kromme gemeten op 60–84 cijfers, SIQS = siqs_v2 (26.2)")
P("\n[1] ijking slaagkans per kromme op de gemeten krommen van 26.4 (6 getallen per cel):")
logk = []
for p, B1, cs in meting:
    pc = P_curve(p, B1, 50 * B1); mean_c = sum(cs) / len(cs)
    P(f"  p = {p:.0e}, B1 = {B1}: model P₁ = {pc:.4f} (verwacht {1/pc:.1f} krommen), gemeten gemiddeld {mean_c:.1f} krommen (mediaan {sorted(cs)[len(cs)//2]}) → κ = {mean_c*pc:.2f}")
    logk.append(math.log(mean_c * pc))
kappa = math.exp(sum(logk) / len(logk))
P(f"  ijkfactor κ (meetkundig gemiddelde van gemeten/model-krommen) = {kappa:.2f}; gebruikt: P₁_eff = P₁/κ (κ > 1: model te optimistisch)")
# --- kosten per kromme meten op 60..84 cijfers (1 kromme B1=300 en B1=3000 zonder vondst, 2 getallen) ---
rng = random.Random(27)
def rand_semiprime(D):
    lo = 10 ** ((D - 1) // 2); hi = 10 ** (D // 2)
    p = E.nextprime(rng.randrange(lo, hi)); q = E.nextprime(rng.randrange(lo, hi))
    while q == p: q = E.nextprime(rng.randrange(lo, hi))
    return p * q
SIQS = {60: 3.6, 66: 10.7, 72: 48.2, 78: 228.0, 84: 997.0}
P("\n[2] gemeten Python-kosten per kromme (ms; stage 1 + stage 2, B2 = 50 B1; gebalanceerd N zodat niets gevonden wordt) en afgeleide kosten voor andere B1 (schaal uit 26.4: 1 : 2,3 : 6,4 : 21,9 : 61 voor B1 = 300 : 1000 : 3000 : 10⁴ : 3·10⁴):")
B1S = [300, 1000, 3000, 10000, 30000, 100000]
SCHAAL = {300: 1.0, 1000: 2.3, 3000: 6.4, 10000: 21.9, 30000: 61.0, 100000: 190.0}
kosten = {}
for D in (60, 66, 72, 78, 84):
    N = rand_semiprime(D)
    ts = {}
    for B1 in (300, 3000):
        t = time.time(); E.ecm_curve(N, B1, 50 * B1, rng.randrange(6, 1 << 31)); ts[B1] = (time.time() - t) * 1e3
    t = time.time(); E.pm1(N, 2000, 100000); tpm1 = (time.time() - t) * 1e3
    # schaal: gebruik gemeten 300 en 3000, interpoleer/extrapoleer de rest met de 26.4-verhoudingen t.o.v. 3000
    kosten[D] = {B1: ts[3000] * SCHAAL[B1] / SCHAAL[3000] for B1 in B1S}; kosten[D][300] = ts[300]; kosten[D]['pm1'] = tpm1
    P(f"  {D} cijfers: ECM B1=300 {ts[300]:.1f} ms, B1=3000 {ts[3000]:.1f} ms, p−1 (2000/10⁵) {tpm1:.1f} ms; afgeleid B1=10⁴ {kosten[D][10000]:.0f}, 3·10⁴ {kosten[D][30000]:.0f}, 10⁵ {kosten[D][100000]:.0f} ms")
# --- p-verdeling per lengte ---
def li(x):
    if x < 3: return 0.0
    L = math.log(x); return x / L * (1 + 1 / L + 2 / L ** 2)
def p_grid(D, nb=400):
    Mlo, Mhi = 10.0 ** (D - 1), 10.0 ** D
    u0, u1 = math.log(3), 0.5 * math.log(Mhi); du = (u1 - u0) / nb
    grid = []
    for i in range(nb):
        u = u0 + (i + 0.5) * du; p = math.exp(u)
        w = du * p / u * (li(Mhi / p) - li(max(Mlo / p, p)))   # dichtheid priemen 1/ln p · aantal q
        if w > 0: grid.append((p, w))
    tot = sum(w for _, w in grid)
    return [(p, w / tot) for p, w in grid]
def P_pm1(p):
    # (p−1)/2 B1-glad met één priem tot B2 (Dickman), zonder torsie; grove benadering, geijkt met dezelfde κ
    return min(1.0, P_curve(p, 2000, 100000, torsie=2) / kappa)
def eval_ladder(D, ladder, grid, use_pm1=True):
    """ladder: lijst (B1, n). E[t] in s; ook kans dat SIQS nodig is en meerkosten voor gebalanceerd."""
    K = kosten[D]; Ts = SIQS[D]
    Et = 0.0; Psiqs = 0.0; fixed = 0.0
    for p, w in grid:
        alive = 1.0; t = 0.0
        if use_pm1:
            c = K['pm1'] / 1e3; pf = P_pm1(p); t += alive * c; alive *= (1 - pf)
        for B1, n in ladder:
            c = n * K[B1] / 1e3
            pc = min(1.0, P_curve(p, B1, 50 * B1) / kappa)
            # verwachte kosten binnen de trap: krommen tot vondst, max n
            if pc >= 1: exp_c = K[B1] / 1e3; psucc = 1.0
            elif pc <= 1e-12: exp_c = n * K[B1] / 1e3; psucc = 0.0
            else:
                psucc = 1 - (1 - pc) ** n; exp_c = (K[B1] / 1e3) * (1 - (1 - pc) ** n) / pc
            t += alive * exp_c; alive *= (1 - psucc)
        t += alive * Ts
        Et += w * t; Psiqs += w * alive
    fixed = (K['pm1'] / 1e3 if use_pm1 else 0.0) + sum(n * K[B1] / 1e3 for B1, n in ladder)
    return Et, Psiqs, fixed
NC = [2, 4, 8, 15, 25, 40, 60, 100, 150, 250]
P("\n[3] verwachte tijd per lengte over de echte p-verdeling (li-gewichten); gretige laddersamenstelling (telkens één trap (B1, krommen) toevoegen, gesorteerd op B1, zolang E[t] daalt):")
P(f"  {'cijfers':>7} {'SIQS s':>8} | {'p−1→SIQS':>9} {'winst':>6} | beste ladder (B1×krommen)                      {'E[t] s':>9} {'winst':>6} {'P(SIQS)':>8} {'meerkost RSA':>12}")
for D in (60, 66, 72, 78, 84):
    grid = p_grid(D)
    Ts = SIQS[D]
    E0 = eval_ladder(D, [], grid, use_pm1=False)[0]
    E1, _, _ = eval_ladder(D, [], grid, use_pm1=True)
    best = ([], *eval_ladder(D, [], grid, True))
    while True:
        cand = None
        used = {B1 for B1, _ in best[0]}
        for B1 in B1S:
            if B1 in used: continue
            for n in NC:
                lad = sorted(best[0] + [(B1, n)])
                r = eval_ladder(D, lad, grid, True)
                if r[0] < best[1] and (cand is None or r[0] < cand[1]): cand = (lad, *r)
        if cand is None: break
        best = cand
    lad, Et, Ps, fixed = best
    P(f"  {D:>7} {Ts:>8.1f} | {E1:>9.3f} {Ts/E1:>6.1f} | {', '.join(f'{B1}×{n}' for B1, n in lad):<45} {Et:>9.3f} {Ts/Et:>6.1f} {Ps:>8.3f} {1 + fixed/Ts:>12.3f}")
P("  (meerkost RSA = (vaste ladderkosten + SIQS)/SIQS voor een gebalanceerd getal waar geen trap slaagt)")
# controle: voorspelde slaagkansen van de 26.5-trappen bij 60 cijfers tegen de gemeten 9/20, 12/20, 16/20, 18/20
grid60 = p_grid(60)
def P_stage_cum(grid, stages):
    tot = 0.0
    for p, w in grid:
        alive = 1.0
        for st in stages:
            if st == 'pm1': alive *= (1 - P_pm1(p))
            else:
                B1, n = st; pc = min(1.0, P_curve(p, B1, 50 * B1) / kappa); alive *= (1 - pc) ** n
        tot += w * (1 - alive)
    return tot
P("\n[4] controle op 26.5 (60 cijfers, 20 getallen): cumulatieve slaagkans van de trappen p−1 | +ECM 300×4 | +1000×8 | +3000×15:")
P(f"  model: {P_stage_cum(grid60, ['pm1']):.2f} | {P_stage_cum(grid60, ['pm1', (300, 4)]):.2f} | {P_stage_cum(grid60, ['pm1', (300, 4), (1000, 8)]):.2f} | {P_stage_cum(grid60, ['pm1', (300, 4), (1000, 8), (3000, 15)]):.2f}")
P("  gemeten (26.5, afzonderlijke trappen op dezelfde 20 getallen): p−1 9/20 = 0,45; ECM 300 0,60; 1000 0,80; 3000 0,90 (afzonderlijk, niet cumulatief, dus ≥ model-cumulatief)")
P("\nLezing: zie r27_p06.md. Kanttekeningen: κ uit 18 getallen; p−1-kans ruw (Dickman op (p−1)/2 met dezelfde κ); ECM-kosten voor B1 ≥ 10⁴ geschaald uit 26.4, niet gemeten;")
P("SIQS-tijden uit 26.2 (72 cijfers: tabelwaarde 48,2 s, agent A meet die in idee 3 opnieuw); de p-verdeling is die van willekeurige oneven semipriemen, niet van RSA-sleutels.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r27_06.txt', 'w').write('\n'.join(out) + '\n')
