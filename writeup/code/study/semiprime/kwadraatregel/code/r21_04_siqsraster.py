"""Ronde 21, idee 4: parameterraster (F, M) voor de eigen SIQS op 54 en 60 cijfers; fit log t = c0 + c1 u + c2 v + c3 u^2 + c4 v^2 + c5 uv met u = ln(F/F0), v = ln(M/M0);
extrapolatie van de optimale verhoudingen naar 100 cijfers (alleen als schatting)."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs as S
PARAMS0 = S.params
from r14_common import los_op
from fractions import Fraction as Fr
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
pr("# Ronde 21 idee 4: parameterraster voor de eigen SIQS (code/siqs.py): F = factorbasisgrootte, M = halve zeefbreedte; s (aantal q's in a) vast per tabel")
pr("# 2 processen, machine met 2 kernen waarop ook de nice-10 RSA-100-run draait (tijden ~1,5x hoger dan zonder); zelfde N en zaad per cijferlengte; t = totale tijd (zeef + lin. alg.)")
def run(digits, fF, fM, sd):
    F0, M0, s0 = PARAMS0(digits)
    F, M = int(F0*fF), int(M0*fM)
    S.params = lambda d: (F, M, s0)
    N, p, q = S.random_semiprime(digits, random.Random(sd))
    g, info = S.siqs(N, verbose=False, seed=sd)
    ok = g in (p, q)
    return F, M, info, ok
res = {}
for digits, grid in ((54, [(fF, fM) for fF in (0.5, 1, 2) for fM in (0.5, 1, 2)]), (60, [(1,1),(2,1),(0.5,1),(1,2),(1,0.5)])):
    F0, M0, s0 = PARAMS0(digits)
    pr(f"\n=== {digits} cijfers: basis F0 = {F0}, M0 = {M0}, s = {s0}")
    pr(f"{'F/F0':>5}{'M/M0':>5}{'F':>7}{'M':>8}{'t tot':>8}{'zeef':>7}{'lin.alg':>8}{'polyn':>7}{'rel':>6}{'rel/pol':>9}{'ms/pol':>8}  ok")
    rows = []
    for fF, fM in grid:
        if time.time() - t0 > 52: pr("  (tijdbudget bereikt, rest overgeslagen)"); break
        F, M, info, ok = run(digits, fF, fM, 7 + digits)
        rows.append((fF, fM, info['t_total'], info['t_sieve'], info['t_la'], info['polys'], info['rels']))
        pr(f"{fF:>5}{fM:>5}{F:>7}{M:>8}{info['t_total']:>8.2f}{info['t_sieve']:>7.2f}{info['t_la']:>8.2f}{info['polys']:>7}{info['rels']:>6}{info['rels']/info['polys']:>9.3f}{1000*info['t_sieve']/info['polys']:>8.2f}  {ok}")
    res[digits] = rows
    if not rows: continue
    best = min(rows, key=lambda r: r[2]); base = next((r for r in rows if r[0] == 1 and r[1] == 1), best)
    pr(f"  snelste: F x{best[0]}, M x{best[1]}: {best[2]:.2f} s tegen basis {base[2]:.2f} s (winst {base[2]/best[2]:.2f}x)")
    if len(rows) >= 6:
        # kwadratische fit in (u, v)
        A = []; y = []
        for fF, fM, t, *_ in rows:
            u, v = math.log(fF), math.log(fM); A.append([1, u, v, u*u, v*v, u*v]); y.append(math.log(t))
        c = [float(x) for x in los_op([[Fr(a) for a in r] for r in A], [Fr(v) for v in y])]
        pr(f"  fit ln t = {c[0]:.3f} + {c[1]:.3f} u + {c[2]:.3f} v + {c[3]:.3f} u^2 + {c[4]:.3f} v^2 + {c[5]:.3f} uv  (u = ln F/F0, v = ln M/M0)")
        # stationair punt
        det = 4*c[3]*c[4] - c[5]**2
        if det > 0 and c[3] > 0:
            u_ = (-2*c[4]*c[1] + c[5]*c[2]) / det; v_ = (-2*c[3]*c[2] + c[5]*c[1]) / det
            pr(f"  minimum van de fit: F x{math.exp(u_):.2f}, M x{math.exp(v_):.2f}, voorspelde t = {math.exp(c[0]+c[1]*u_+c[2]*v_+c[3]*u_*u_+c[4]*v_*v_+c[5]*u_*v_):.2f} s (basis {math.exp(c[0]):.2f} s)")
        else:
            pr(f"  fit heeft geen minimum binnen het raster (det = {det:.3f}, c3 = {c[3]:.3f}): optimum op de rand")
        res[digits + 1000] = c
pr("\nLezing. Bekende vuistregels (Contini 1997, Silverman 1987): F ~ L_N[1/2, 1/2]^{~0,9}, M ~ 10^5-10^6; de tabel in siqs.py volgt die orde. De fit hierboven is een eerste-orde-correctie")
pr("op de tabel; extrapolatie naar 100 cijfers (F = 30 000, M = 524 288) is alleen een schatting: de optimale factor verschuift met de cijferlengte (grotere F helpt meer als de")
pr("Dickman-u groter is) en de lineaire algebra (Python, O(F^2)) weegt bij 100 cijfers zwaarder, dus een grotere F is daar duurder dan de zeeftijd alleen suggereert.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r21_04.txt', 'w').write('\n'.join(out) + '\n')
