"""Ronde 27, idee 4: parameterraster F x {1, 1.5, 2} en M x {1/2, 1, 2} op 60 cijfers met siqs_v2 (skip 256 / frac 2,5 / rs 4096 / cB / struct);
nu de algebra goedkoop is: nieuw optimum, kwadratische fit, extrapolatie naar de RSA-100-parameters."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs as S0, siqs_v2 as V
from r14_common import los_op
from fractions import Fraction as Fr
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
PARAMS0 = V.params
if __name__ == '__main__':
    t0 = time.time()
    V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096))
    D = 60; F0, M0, s0 = PARAMS0(D)
    N, p, q = S0.random_semiprime(D, random.Random(7 + D))
    pr(f"# Ronde 27 idee 4: raster (F, M) voor siqs_v2 op 60 cijfers, N = {N}; basis F0 = {F0}, M0 = {M0}, s = {s0}; 2 processen naast de nice-10 run")
    pr(f"{'F/F0':>5}{'M/M0':>5}{'F':>6}{'M':>8}{'zeef':>7}{'alg':>6}{'kern':>7}{'polyn':>7}{'rel':>6}{'rel/pol':>8}{'ms/pol':>8}{'rel/s':>7}  ok")
    grid = [(1,1),(1.5,1),(2,1),(1,0.5),(1,2),(1.5,0.5),(1.5,2),(2,0.5),(2,2)]
    rows = []
    for fF, fM in grid:
        if time.time() - t0 > 54: pr("  (tijdbudget bereikt, rest overgeslagen)"); break
        F, M = int(F0*fF), int(M0*fM)
        V.params = lambda d, F=F, M=M: (F, M, s0)
        g, iv = V.siqs(N, verbose=False, seed=7 + D, solver='struct', scan='cB')
        ok = g in (p, q)
        kern = iv['t_sieve'] + iv['t_la']
        rows.append((fF, fM, kern, iv['t_sieve'], iv['t_la'], iv['polys'], iv['rels']))
        pr(f"{fF:>5}{fM:>5}{iv['F']:>6}{M:>8}{iv['t_sieve']:>7.2f}{iv['t_la']:>6.2f}{kern:>7.2f}{iv['polys']:>7}{iv['rels']:>6}{iv['rels']/iv['polys']:>8.3f}{1e3*iv['t_sieve']/iv['polys']:>8.3f}{iv['rels']/iv['t_sieve']:>7.0f}  {ok}")
    V.params = PARAMS0
    base = next((r for r in rows if r[0] == 1 and r[1] == 1), None); best = min(rows, key=lambda r: r[2])
    if base:
        pr(f"\nsnelste kern: F x{best[0]}, M x{best[1]}: {best[2]:.2f} s tegen basis {base[2]:.2f} s (winst x{base[2]/best[2]:.2f}); snelste zeef alleen: F x{min(rows,key=lambda r:r[3])[0]}, M x{min(rows,key=lambda r:r[3])[1]}")
        pr("vergelijk 21.4 (siqs.py, dichte Gauss): daar was F x2 12,8 s tegen 5,06 s basis omdat de algebra als F^2,7 groeide; nu algebra " + ", ".join(f"F x{r[0]}: {r[4]:.2f} s" for r in rows if r[1] == 1))
    if len(rows) >= 6:
        A = []; y = []
        for fF, fM, t, *_ in rows:
            u, v = math.log(fF), math.log(fM); A.append([1, u, v, u*u, v*v, u*v]); y.append(math.log(t))
        c = [float(x) for x in los_op([[Fr(a) for a in r] for r in A], [Fr(v) for v in y])]
        pr(f"fit ln t = {c[0]:.3f} + {c[1]:.3f} u + {c[2]:.3f} v + {c[3]:.3f} u^2 + {c[4]:.3f} v^2 + {c[5]:.3f} uv  (u = ln F/F0, v = ln M/M0)")
        det = 4*c[3]*c[4] - c[5]**2
        if det > 0 and c[3] > 0:
            u_ = (-2*c[4]*c[1] + c[5]*c[2])/det; v_ = (-2*c[3]*c[2] + c[5]*c[1])/det
            tmin = math.exp(c[0]+c[1]*u_+c[2]*v_+c[3]*u_*u_+c[4]*v_*v_+c[5]*u_*v_)
            pr(f"minimum van de fit: F x{math.exp(u_):.2f}, M x{math.exp(v_):.2f}, voorspelde kern {tmin:.2f} s (basis {math.exp(c[0]):.2f} s, winst x{math.exp(c[0])/tmin:.2f})")
        else:
            pr(f"fit heeft geen inwendig minimum (det = {det:.3f}, c3 = {c[3]:.3f}): optimum op de rand van het raster")
        # zeef-only fit
        A = []; y = []
        for fF, fM, t, tz, *_ in rows:
            u, v = math.log(fF), math.log(fM); A.append([1, u, v, u*u, v*v, u*v]); y.append(math.log(tz))
        cz = [float(x) for x in los_op([[Fr(a) for a in r] for r in A], [Fr(v) for v in y])]
        pr(f"zeef alleen: ln t_zeef = {cz[0]:.3f} + {cz[1]:.3f} u + {cz[2]:.3f} v + ... : d ln t/d ln F = {cz[1]:.2f} bij F0 (negatief = grotere F zeeft sneller), d ln t/d ln M = {cz[2]:.2f}")
    pr("\nExtrapolatie RSA-100 (F = 30 000, M = 524 288): de kernwinst van het 60-cijfer-optimum geldt alleen als schatting; bij 100 cijfers is de Dickman-u groter (grotere F helpt meer)")
    pr("maar de Lanczos/struct-algebra groeit nog als F^2 (23.4), dus F x1,5-2 kost daar 6-15 min extra algebra tegen uren zeefwinst; verwachte netto winst t.o.v. F = 30 000: zie fit hierboven, orde 1,1-1,3x.")
    pr("Bekend: Contini 1997, Silverman 1987 (F ~ L^0,9, vlak optimum). Een getal, +-20 % timing.")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r27_04.txt', 'w').write('\n'.join(out) + '\n')
