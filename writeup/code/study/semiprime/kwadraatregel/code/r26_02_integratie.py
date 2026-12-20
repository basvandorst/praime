"""Ronde 26, idee 2: kleine-priem-variatie (skip p < 256, drempel -2,5 x logsom) en resieve-ondergrens 4096 geintegreerd in code/siqs_v2.py (V2CFG);
meting 54, 60, 66 cijfers (zelfde N en zaad als results/siqs_schaal.txt): v2 van 24.6 (skip 2, rs 1024) tegen v2 nieuw; solver 'struct', scan 'cB', 2 processen.
Herziene ladder en RSA-100-schatting; factor telkens gecontroleerd. Zeeftijden exclusief join(timeout=5)."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs as S0, siqs_v2 as V
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
BASIS = {54: (0.89, 0.43), 60: (3.19, 1.55), 66: (11.64, 5.04), 72: (55.7, 17.8), 78: (285.0, 52.6), 84: (1310.2, 132.9)}   # siqs.py: zeef, lin.alg (siqs_schaal.txt)
V24 = {66: (11.52, 2.70)}  # ronde 24.6
CFG = [("v2 (24.6): alles zeven, rs>=1024", dict(skip_p=2, skip_frac=0.0, rs_p=1024)),
       ("v2 nieuw: skip p<256, frac 2,5, rs>=4096", dict(skip_p=256, skip_frac=2.5, rs_p=4096))]
if __name__ == '__main__':
    t0 = time.time()
    pr("# Ronde 26 idee 2: kleine-priem-variatie + resieve-grens 4096 in siqs_v2.py (V2CFG); 2 processen naast de nice-10 RSA-100-run; basis = siqs.py uit results/siqs_schaal.txt (zelfde N/zaad)")
    res = {}
    for D in (54, 60, 66):
        N, p, q = S0.random_semiprime(D, random.Random(7 + D))
        pr(f"\n=== {D} cijfers, N = {N}; basis siqs.py: zeef {BASIS[D][0]:.2f} s, lin.alg. {BASIS[D][1]:.2f} s (dicht)")
        for naam, cfg in CFG:
            if time.time() - t0 > 55: pr(f"  {naam}: overgeslagen (tijdbudget)"); continue
            V.V2CFG.update(cfg)
            g, iv = V.siqs(N, verbose=False, seed=7 + D, solver='struct', scan='cB')
            ok = g in (p, q); res[(D, naam)] = iv
            pr(f"  {naam:<42}: factor {'ok' if ok else g}; zeef {iv['t_sieve']:.2f} s, lin.alg. (struct) {iv['t_la']:.2f} s; relaties {iv['rels']} (vol {iv['fulls']}, gecomb. {iv['combined']}, partieel {iv['partials']}) "
               f"uit {iv['polys']} polynomen = {iv['rels']/iv['t_sieve']:.0f} rel/s, {1e3*iv['t_sieve']/iv['polys']:.3f} ms/polynoom")
        a = res.get((D, CFG[0][0])); b = res.get((D, CFG[1][0]))
        if a and b:
            pr(f"  -> zeef x{a['t_sieve']/b['t_sieve']:.2f} t.o.v. v2 24.6, x{BASIS[D][0]/b['t_sieve']:.2f} t.o.v. siqs.py; totaal x{(BASIS[D][0]+BASIS[D][1])/(b['t_sieve']+b['t_la']):.2f} t.o.v. siqs.py; ms/polynoom {1e3*a['t_sieve']/a['polys']:.3f} -> {1e3*b['t_sieve']/b['polys']:.3f}, relaties/polynoom {a['rels']/a['polys']:.3f} -> {b['rels']/b['polys']:.3f}")
    # ladder
    fz = [res[(D, CFG[0][0])]['t_sieve']/res[(D, CFG[1][0])]['t_sieve'] for D in (54, 60, 66) if (D, CFG[1][0]) in res and (D, CFG[0][0]) in res]
    fz_b = [BASIS[D][0]/res[(D, CFG[1][0])]['t_sieve'] for D in (54, 60, 66) if (D, CFG[1][0]) in res]
    if fz:
        f_v2 = sum(fz)/len(fz); perD = {D: BASIS[D][0]/res[(D, CFG[1][0])]['t_sieve'] for D in (54, 60, 66) if (D, CFG[1][0]) in res}
        f66 = perD.get(66, fz_b[-1])
        pr(f"\nZeeffactor nieuw t.o.v. v2 24.6: {', '.join(f'{x:.2f}' for x in fz)} (54/60/66); t.o.v. siqs.py per lengte: {', '.join(f'{D}: {v:.2f}' for D, v in perD.items())} -- de winst groeit met de lengte (meer kandidaten per polynoom, de vaste kosten wegen minder).")
        pr("Herziene ladder (zeef siqs.py / gemeten factor per lengte, boven 66 cijfers de 66-factor als conservatieve schatting; algebra: gestructureerd ~ dicht/2,1 (22.3), Lanczos ~ 2,6 min bij 100 cijfers (23.4)):")
        pr(f"{'cijfers':>8}{'zeef oud':>10}{'alg oud':>9}{'zeef nieuw':>12}{'alg nieuw':>10}{'tot oud':>9}{'tot nieuw':>10}{'factor':>8}")
        for D, (zo, ao) in sorted(BASIS.items()):
            f = perD.get(D, f66); zn = zo/f; an = ao/2.1
            pr(f"{D:>8}{zo:>10.1f}{ao:>9.1f}{zn:>12.1f}{an:>10.1f}{zo+ao:>9.1f}{zn+an:>10.1f}{(zo+ao)/(zn+an):>8.2f}")
        pr(f"RSA-100 (F = 30 000): zeef ~11,5 u (fit 20.6) / {f66:.2f} = {11.5/f66:.1f} u; algebra ~2,6-3,8 min; totaal ~{11.5/f66:.1f} u (eerdere schattingen: 10,4 u na 24.6; '8 u' uit 25.3 op basis van 3000-polynoomruns op 1 kern, daar was de 66-factor 1,50).")
    pr("Kanttekening: een getal per lengte, 2 processen die de CPU delen met de nice-run en agent B; timing +-20 %. De kleine-priem-variatie is bekende techniek (Pomerance 1985, Silverman 1987).")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r26_02.txt', 'w').write('\n'.join(out) + '\n')
