"""Ronde 24, idee 6: 66 cijfers met de nieuwe pijplijn (code/siqs_v2.py = kopie van siqs.py met gestructureerde Gauss 22.3, blok-Lanczos 23.4,
C-resieve/scan modus B 23.3). Basis = origineel siqs.py (zelfde N en zaad). Zeeftijden exclusief de join(timeout=5)-vertekening.
Herziene ladder t(cijfers) en RSA-100-schatting uit de gemeten factoren."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs as S0, siqs_v2 as V
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
if __name__ == '__main__':
    t0 = time.time(); D = 66
    N, p, q = S0.random_semiprime(D, random.Random(7 + D))
    pr(f"# Ronde 24 idee 6: {D} cijfers, N = {N}; 2 processen naast de nice-10 RSA-100-run (en agent A); zelfde N/zaad als results/siqs_schaal.txt (daar: 16,74 s = zeef 11,64 + lin.alg. 5,04)")
    pr("# basis = code/siqs.py (hits() + Python-deling, LP = 100 pmax, dichte Gauss); v2 = code/siqs_v2.py met scan cB (resieve + C-verwerking, enkelvoudige grote priemen tot pmax^2) en drie oplossers op dezelfde matrix")
    g, ib = S0.siqs(N, verbose=False, seed=7 + D)
    pr(f"\nbasis siqs.py: factor {'ok' if g in (p, q) else g}; zeef {ib['t_sieve']:.2f} s, lin.alg. (dicht) {ib['t_la']:.2f} s; relaties {ib['rels']} (vol {ib['fulls']}, gecombineerd {ib['combined']}) uit {ib['polys']} polynomen = {ib['rels']/ib['t_sieve']:.1f} rel/s, {1e3*ib['t_sieve']/ib['polys']:.2f} ms/polynoom")
    keep = []
    g, iv = V.siqs(N, verbose=False, seed=7 + D, solver='dense', scan='cB', keep_rels=keep)
    rels, fb = keep[0]; F = iv['F']
    pr(f"v2 scan cB:    factor {'ok' if g in (p, q) else g}; zeef {iv['t_sieve']:.2f} s (factor {ib['t_sieve']/iv['t_sieve']:.2f}); relaties {iv['rels']} (vol {iv['fulls']}, gecombineerd {iv['combined']}, partiëlen {iv['partials']}) uit {iv['polys']} polynomen = {iv['rels']/iv['t_sieve']:.1f} rel/s, {1e3*iv['t_sieve']/iv['polys']:.2f} ms/polynoom; LP < pmax^2 = {iv['pmax']**2}")
    pr(f"  relaties per polynoom: basis {ib['rels']/ib['polys']:.3f}, v2 {iv['rels']/iv['polys']:.3f} (factor {(iv['rels']/iv['polys'])/(ib['rels']/ib['polys']):.2f}); ms per polynoom: basis {1e3*ib['t_sieve']/ib['polys']:.2f}, v2 {1e3*iv['t_sieve']/iv['polys']:.2f}")
    V.FBG = fb; tla = {}
    for solver in ('dense', 'struct', 'lanczos'):
        t = time.time(); gg, st = V.solve_any(rels, F, N, solver); tla[solver] = time.time() - t
        pr(f"  oplosser {solver:8s}: {tla[solver]:.2f} s, factor {'ok' if gg in (p, q) else gg}, {st}")
    best_la = min(tla.values()); best_s = min(tla, key=tla.get)
    tb = ib['t_sieve'] + ib['t_la']; tv = iv['t_sieve'] + best_la
    pr(f"\nTotaal {D} cijfers: basis {tb:.2f} s -> v2 (cB + {best_s}) {tv:.2f} s: factor {tb/tv:.2f} (zeef x{ib['t_sieve']/iv['t_sieve']:.2f}, algebra x{ib['t_la']/best_la:.2f})")
    # ladder
    fz = ib['t_sieve'] / iv['t_sieve']
    pr("\nHerziene ladder (zeef uit results/siqs_schaal.txt gedeeld door de gemeten zeeffactor; algebra: dicht ~ F^2,7 geijkt op 13 min bij F = 30 000 (21.4), gestructureerd /2,1 (22.3), Lanczos ~2,6 min bij 100 cijfers (23.4)):")
    sch = {}
    for line in open('results/siqs_schaal.txt'):
        if line.startswith('SCHAAL') or line.split()[:1] and line.split()[0].isdigit():
            parts = line.replace('SCHAAL', '').split()
            try: sch[int(parts[0])] = (float(parts[1]), float(parts[2]), float(parts[3]), int(parts[4]))
            except Exception: pass
    pr(f"{'cijfers':>8}{'zeef oud':>10}{'alg oud':>9}{'zeef v2':>9}{'alg v2':>8}{'tot oud':>9}{'tot v2':>8}{'factor':>8}")
    for d in sorted(sch):
        tz, ts, tl, Fd = sch[d]
        la_new = min(tl / 2.1, 156 * (Fd / 30000) ** 2.0 + 0.3)   # gestructureerd of Lanczos-schaal (c_B w n^2 ~ n^2)
        pr(f"{d:>8}{ts:>10.1f}{tl:>9.1f}{ts/fz:>9.1f}{la_new:>8.1f}{ts+tl:>9.1f}{ts/fz+la_new:>8.1f}{(ts+tl)/(ts/fz+la_new):>8.2f}")
    rsa_sieve_h = 11.5 / fz
    pr(f"\nRSA-100 (F = 30 000): zeef ~11,5 u (fit 20.6) / {fz:.2f} = {rsa_sieve_h:.1f} u; algebra 13 min dicht -> ~3,8 min gestructureerd of ~2,6 min Lanczos; totaal ~{rsa_sieve_h:.1f} u.")
    pr("Kanttekening: één getal, 2 processen die de CPU delen met de nice-run en agent A (timing ±20 %); de zeef zelf (sieve_block) is ongewijzigd, de winst zit in kandidaatverwerking en grotere LP; DLP blijft uit (23.3).")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r24_06.txt', 'w').write('\n'.join(out) + '\n')
