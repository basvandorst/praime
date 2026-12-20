"""Ronde 26, idee 4: ECM in Python-bignum (code/r26_ecm.py) voor N van 40, 50, 60 cijfers met p = 1e10 ... 1e18 (q = nextprime(N_doel/p)).
ms per kromme (stage 1 + stage 2, B2 = 50 B1) per B1 en cijferlengte; echte krommen/vondsten voor p <= 1e14; verwachte krommen voor grotere p uit
onze C-metingen (20.4) en de GMP-ECM-tabel (Zimmermann, bekend); kruising ECM/SIQS per cijferlengte tegen het fasediagram 20.5/22.6."""
import sys, time, math, random
sys.path.insert(0, 'code')
import r26_ecm as E
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
rnd = random.Random(26)
def maak(D, p):
    q = E.nextprime(10**(D-1) * 3 // p + rnd.randrange(10**(D-3)) )
    return p * q, q
pr("# Ronde 26 idee 4: Python-bignum Montgomery-ECM (Suyama; stage 1 gebundelde priemmachten; stage 2 baby/giant D = 210/2310, B2 = 50 B1); 1 kern naast de nice-10 RSA-100-run.")
# 1) ms per kromme
pr("\n[1] ms per kromme (stage 1 + stage 2), gemiddeld over 3 krommen zonder vondst (q, p groot):")
B1s = [300, 1000, 3000, 10000, 30000]
pr(f"{'cijfers N':>10} | " + ''.join(f"{'B1='+str(b):>12}" for b in B1s))
MS = {}
for D in (40, 50, 60):
    N, q = maak(D, E.nextprime(10**19 + 7))
    row = []
    for B1 in B1s:
        if B1 == 30000 and time.time() - t0 > 25: row.append(float('nan')); continue
        t = time.time(); nc = 3 if B1 < 30000 else 1
        for c in range(nc): E.ecm_curve(N, B1, 50*B1, 1000 + c)
        MS[(D, B1)] = (time.time() - t) / nc * 1e3; row.append(MS[(D, B1)])
    pr(f"{D:>10} | " + ''.join(f"{v:>12.1f}" for v in row))
# 2) echte vondsten voor p = 1e10, 1e12, 1e14
pr("\n[2] echte vondsten: krommen tot de factor (max 60), tijd; B1 per p-grootte: 1e10: 300, 1e12: 1000, 1e14: 3000 (B2 = 50 B1); 2 getallen per cel waar tijd is")
pr(f"{'cijfers':>8}{'p':>8}{'B1':>7} | {'krommen':>14}{'tijd s':>14}{'ok':>5}")
CURVES = {}
for lp, B1 in ((10, 300), (12, 1000), (14, 3000)):
    for D in (40, 50, 60):
        if time.time() - t0 > 48: pr(f"{D:>8}{'1e'+str(lp):>8}{B1:>7} | overgeslagen (tijdbudget)"); continue
        cs = []; ts = []; oks = 0
        for rep in range(2):
            p = E.nextprime(10**lp + rnd.randrange(10**(lp-2))); N, q = maak(D, p)
            t = time.time(); f, c = E.ecm(N, B1, 50*B1, 60, rnd); ts.append(time.time() - t); cs.append(c)
            if f in (p, q): oks += 1
            if time.time() - t0 > 50: break
        CURVES[(lp, D)] = (sum(cs)/len(cs), sum(ts)/len(ts))
        pr(f"{D:>8}{'1e'+str(lp):>8}{B1:>7} | {'/'.join(str(c) for c in cs):>14}{'/'.join(f'{x:.2f}' for x in ts):>14}{oks:>3}/{len(cs)}")
# 3) verwachte tijd per p-grootte en kruising met SIQS
# verwachte krommen (met stage 2): eigen C-metingen 20.4 (p=1e13, B1=1000: 11; p=1e15, B1=3000: 31) en GMP-ECM-tabel (Zimmermann): 15 cijfers B1=2000 25 krommen; 20: 11000 90; 25: 50000 300
TAB = {10: (300, 4), 12: (1000, 7), 13: (1000, 11), 14: (3000, 15), 15: (3000, 31), 16: (11000, 40), 17: (11000, 60), 18: (11000, 90), 20: (50000, 150)}
pr("\n[3] verwachte ECM-tijd = krommen x ms/kromme (ms per kromme ~ B1 geinterpoleerd uit [1]) tegen SIQS (siqs_v2 nieuw, 26.2: 40 c. ~0,07 s, 50 c. ~0,45 s, 60 c. ~3,6 s):")
SIQS = {40: 0.07, 50: 0.45, 60: 3.6}
pr(f"{'cijfers':>8} | " + ''.join(f"{'p=1e'+str(lp):>11}" for lp in sorted(TAB)) + " | kruising ECM/SIQS (log10 p)")
def ms_curve(D, B1):
    xs = sorted(b for (d, b) in MS if d == D and MS[(d, b)] == MS[(d, b)])
    if B1 <= xs[0]: return MS[(D, xs[0])] * B1 / xs[0]
    if B1 >= xs[-1]: return MS[(D, xs[-1])] * B1 / xs[-1]
    for a, b in zip(xs, xs[1:]):
        if a <= B1 <= b:
            fa, fb = MS[(D, a)], MS[(D, b)]
            return fa * (fb/fa) ** (math.log(B1/a)/math.log(b/a))
for D in (40, 50, 60):
    row = []; cross = None; prev = None
    for lp in sorted(TAB):
        B1, nc = TAB[lp]
        if (lp, D) in CURVES and CURVES[(lp, D)][0] < 60: nc_use = CURVES[(lp, D)][0]; tag = '*'
        else: nc_use = nc; tag = ''
        tE = nc_use * ms_curve(D, B1) / 1e3; row.append(f"{tE:>10.3f}{tag}")
        if prev is not None and prev[1] < SIQS[D] <= tE and cross is None:
            cross = prev[0] + (lp - prev[0]) * math.log(SIQS[D]/prev[1]) / math.log(tE/prev[1])
        prev = (lp, tE)
    pr(f"{D:>8} | " + ''.join(row) + f" | {cross:.1f}" if cross else f"{D:>8} | " + ''.join(row) + " | > 20")
pr("  (* = krommen echt gemeten in [2]; overige uit TAB: eigen C-metingen 20.4 voor 1e13/1e15, GMP-ECM-tabel voor 15/20/25 cijfers, geinterpoleerd)")
pr("Vergelijk fasediagram 20.5/22.6: grens ECM/SIQS bij 40 cijfers log10 p ~ 15,6 (theta 8,9), 50 cijfers ~ 17,8 (theta 15,3), 60 cijfers ~ 19,9 (theta 17,2).")
pr("Bekend: ECM (Lenstra 1987), Montgomery-ladder, Suyama, stage 2 (Brent/Montgomery); nieuw is alleen de Python-meting en de kruising op deze machine.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r26_04.txt', 'w').write('\n'.join(out) + '\n')
