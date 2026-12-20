"""Ronde 29, idee 2: v3 = v2 (skip p<256, resieve 4096, C-scan cC) + M4RI-algebra in C (solver='c') + F x 1 / F x 2, op 60, 66, 72 cijfers."""
import sys, os, time, random, math
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs_v2 as V
V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096)); V.CHECK = False
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
params0 = V.params
if __name__ == '__main__':
    pr("# Ronde 29 idee 2: v3 = v2 + M4RI (C) + F x 1 / F x 2; één run per cel, 2 processen naast de nice-10 RSA-100-run")
    pr("cijfers Fmul   F     M      zeef(s)  algebra(s) totaal  rels   polys   factor")
    res = {}
    for D in (60, 66, 72):
        for fm in (1, 2):
            if D == 72 and fm == 2 and res.get((72, 1), {}).get('t_sieve', 0) > 50:
                pr(f"{D}  x{fm}: overgeslagen (F x 1 duurde al {res[(72,1)]['t_sieve']:.0f} s zeef)"); continue
            V.params = (lambda f0: (lambda d: (f0(d)[0]*fm, f0(d)[1], f0(d)[2])))(params0)
            N, p, q = V.random_semiprime(D, random.Random(7 + D))
            t = time.time()
            g, info = V.siqs(N, verbose=False, seed=7 + D, solver='c', scan='cC')
            t = time.time() - t
            ok = g in (p, q)
            res[(D, fm)] = dict(info, ok=ok, wall=t)
            pr(f"{D:3d}    x{fm}  {info['F']:6d} {info['M']:7d}  {info['t_sieve']:7.2f}  {info['t_la']:8.3f}  {info['t_sieve']+info['t_la']:7.2f}  {info['rels']:6d} {info['polys']:7d}   {'ok' if ok else g}")
    V.params = params0
    pr("\nVergelijking (zeef + algebra, kern): siqs.py v1 (siqs_schaal): 60: 4,85 s, 66: 16,7 s, 72: 73,7 s; v2 (26.2/27.3): 60: 3,6 s, 66: 10,7 s, 72: 44,8 s")
    v1 = {60: 4.85, 66: 16.7, 72: 73.7}; v2 = {60: 3.6, 66: 10.7, 72: 44.8}
    for D in (60, 66, 72):
        a = res.get((D, 1)); b = res.get((D, 2))
        if a:
            ta = a['t_sieve'] + a['t_la']
            s = f"  {D} cijfers: v3 F x 1 {ta:.2f} s (v1/v3 = {v1[D]/ta:.2f}, v2/v3 = {v2[D]/ta:.2f})"
            if b:
                tb = b['t_sieve'] + b['t_la']; s += f"; F x 2 {tb:.2f} s (zeef {a['t_sieve']/b['t_sieve']:.2f}x sneller, algebra {b['t_la']:.2f} s; v1/v3 = {v1[D]/tb:.2f})"
            pr(s)
    # projectie RSA-100
    gains = [res[(D,1)]['t_sieve']/res[(D,2)]['t_sieve'] for D in (60, 66, 72) if (D,2) in res and (D,1) in res]
    if gains:
        gF2 = sum(gains)/len(gains)
        pr(f"\nRSA-100-projectie: v1-zeef 11,5 u (lopende run: ~13 u, zie 29.3); v2-zeef 7,5 u (27.3); met F x 2 en C-algebra: zeef 7,5 / {gF2:.2f} = {7.5/gF2:.1f} u + algebra ≈ 1–5 min (28.3: 60k x 60k in C ≈ 5 min dicht, ~1 min na reductie)")
        pr(f"   (F x 2-zeefwinst gemeten {', '.join(f'{g:.2f}' for g in gains)} op 60/66/72; ronde 21.4/27.4 gaf 1,31 op 60 cijfers)")
    open('results/r29_02.txt', 'w').write('\n'.join(out) + '\n')
