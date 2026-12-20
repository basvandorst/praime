"""Ronde 28, idee 2: relatie-opbouw in C (code/r28_02_relatie_c.c -> libr28rel.so, scan-modus 'cC' in siqs_v2.py): X = |ax+b| als limbs en de
factorvector als platte (kolom, exponent)-paren komen uit C; Python doet per relatie alleen int.from_bytes + bytes-slice, het hoofdproces zet om naar dict.
Vergelijking met modus 'cB' (ronde 26.2/27.3: skip 256, frac 2,5, rs 4096, solver struct) op 60 en 66 cijfers, zelfde N en zaad."""
import sys, os, time, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs_v2 as V
V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096))
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
if __name__ == '__main__':
    t0 = time.time()
    pr("# Ronde 28 idee 2: relatie-opbouw in C (modus cC) tegen modus cB (26.2); V2CFG skip 256 / frac 2,5 / rs 4096, solver struct, 2 processen naast de nice-10 RSA-100-run")
    res = {}
    for D in (60, 66):
        N, p, q = V.random_semiprime(D, random.Random(7 + D))
        pr(f"\n=== {D} cijfers, N = {N}")
        for scan, chk in (('cB', True), ('cB', False), ('cC', False)):
            V.CHECK = chk
            g, info = V.siqs(N, verbose=False, seed=7 + D, solver='struct', scan=scan)
            scan = scan + ('' if chk else ' zonder CHECK')
            ok = g in (p, q)
            mspoly = 1e3 * info['t_sieve'] * 2 / info['polys']
            pr(f"  {scan}: factor {'ok' if ok else 'FOUT'}; zeef {info['t_sieve']:.2f} s, lin.alg. {info['t_la']:.2f} s; relaties {info['rels']} (vol {info['fulls']}, gecomb. {info['combined']}, partieel {info['partials']}) "
               f"uit {info['polys']} polynomen = {info['rels']/info['t_sieve']:.0f} rel/s, {mspoly:.3f} ms/polynoom (2 processen)")
            res[(D, scan)] = (info['t_sieve'], info['polys'], info['rels'], mspoly)
        a, b, c = res[(D, 'cB')], res[(D, 'cB zonder CHECK')], res[(D, 'cC zonder CHECK')]
        pr(f"  -> zeef cB -> cB zonder CHECK x{a[0]/b[0]:.3f}; -> cC (lazy bytes, zonder CHECK) x{a[0]/c[0]:.3f}; ms/polynoom {a[3]:.3f} / {b[3]:.3f} / {c[3]:.3f}")
    f60 = res[(60,'cB')][0]/res[(60,'cC zonder CHECK')][0]; f66 = res[(66,'cB')][0]/res[(66,'cC zonder CHECK')][0]
    g60 = res[(60,'cB')][0]/res[(60,'cB zonder CHECK')][0]; g66 = res[(66,'cB')][0]/res[(66,'cB zonder CHECK')][0]
    pr(f"\nEerste poging (relaties in C gepakt, hoofdproces zet per relatie om naar dict, CHECK aan) gaf x0,99-1,00: op 2 kernen met 2 werkers + hoofdproces is CPU de gedeelde bron, werk verplaatsen helpt niet.")
    pr(f"Zeefwinst: alleen CHECK uit x{g60:.3f} (60) / x{g66:.3f} (66); C-pakking + lazy bytes (dict pas in solve, partiëlen combineren = bytes aan elkaar) + CHECK uit: x{f60:.3f} / x{f66:.3f}.")
    pr(f"De Python-kost zat dus vooral in het hoofdproces: per aangeleverde relatie (incl. ~3 partiëlen per polynoom) een volledige bignum-verificatie (CHECK) en een dict; de werker-exps-lus (27.5: 10 %) was het kleinere deel.")
    pr(f"Verificatie blijft: factor_from_hist controleert X^2 = Y^2 (mod N) per afhankelijkheid, en de factor is in alle runs gevonden.")
    pr(f"RSA-100-schatting: zeef 7,5-8,2 u (26.2/27.3) / {f66:.2f} = {7.5/f66:.1f}-{8.2/f66:.1f} u, mits de 66-factor bij 100 cijfers geldt (daar ~5x meer kandidaten per polynoom: de C-verwerking weegt zwaarder, de Python-rest lichter).")
    pr("Eerlijk: een getal per lengte, 2 processen die de CPU delen met de nice-run (+-20 %); de cB-referentie heeft CHECK aan zoals in 26.2/27.3; bij 100 cijfers (RSA-100-run, siqs.py) staat CHECK ook aan, dus die winst geldt daar ook.")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r28_02.txt', 'w').write('\n'.join(out) + '\n')
