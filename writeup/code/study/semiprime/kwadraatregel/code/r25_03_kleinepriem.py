"""Ronde 25, idee 3: kleine-priem-variatie (priemen < P_skip niet zeven, drempel verlaagd met de verwachte bijdrage; bekend: Pomerance/Silverman 1987)
en tijdprofiel per polynoom (zeef+scan, resieve, kandidaatverwerking, Gray-code-wortelupdate, rest = polynoomwissel/Python) voor 60 en 66 cijfers.
Pijplijn = run() van 23.3 (modus B, resieve in C, p >= 1024 via tweede zeefpas) met bron-patch: sieve_block begint bij index SKIPIDX en init krijgt
SKIP_FRAC maal de verwachte som van de overgeslagen logs (2 log2 p / p per priem, twee wortels)."""
import sys, os, time, math, random, inspect, ctypes
sys.path.insert(0, 'code')
import r23_03_resieve as R
import siqs as S
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
src = inspect.getsource(R.run)
a1 = "    thr = int(round(thr_log2*scale)); init = 128 - thr\n"
assert a1 in src
src = src.replace(a1, a1 + """    SKIPIDX = 1; INIT2 = init; EXP_SMALL = 0.0
    if SKIP_P > 2:
        SKIPIDX = sum(1 for p in fb if p < SKIP_P)
        EXP_SMALL = sum(2*logs[i]/fb[i] for i in range(1, SKIPIDX))
        INIT2 = min(255, max(0, int(round(init + SKIP_FRAC*EXP_SMALL))))
""")
a2 = "            LIB.sieve_block(Sv, L, primes_c, logs, r1, r2, F, 1, M, init)"
assert a2 in src
src = src.replace(a2, "            LIB.sieve_block(Sv, L, primes_c, logs, r1, r2, F, SKIPIDX, M, INIT2)")
a3 = "                b = b + 2*sign*B[v]; LIB.update_roots(r1, r2, d_arrays[v], primes_c, F, sign)"
assert a3 in src
src = src.replace(a3, "                tr0 = time.time(); b = b + 2*sign*B[v]; LIB.update_roots(r1, r2, d_arrays[v], primes_c, F, sign); stat['t_roots'] += time.time() - tr0")
src = src.replace("stat = dict(cand=0,", "stat = dict(t_roots=0.0, cand=0,")
src = src.replace("    stat.update(F=F, M=M,", "    stat['skipidx'] = SKIPIDX; stat['init'] = (init, INIT2, EXP_SMALL); stat['scale'] = scale\n    stat.update(F=F, M=M,")
src = src.replace("                RS.resieve(cand, nc, mark, L, primes_c, r1, r2, F, FIRST, M, lists, counts, MAXPER)",
                  "                if nc: RS.resieve(cand, nc, mark, L, primes_c, r1, r2, F, FIRST, M, lists, counts, MAXPER)")
ns = R.__dict__; ns['SKIP_P'] = 2; ns['SKIP_FRAC'] = 1.0
exec(compile(src, 'r23_03_run_patched_r25_03', 'exec'), ns); run = ns['run']
def tot(st): return st['t_sieve'] + st['t_proc'] + st['t_hits']
def extrap(st, need):
    n = st['polys']; al = st['full']/n; be = st['cyc']/n**2
    return (-al + math.sqrt(al*al + 4*be*need))/(2*be) if be > 0 else need/al
pr("# Ronde 25 idee 3: kleine-priem-variatie en tijdprofiel per polynoom; pijplijn 23.3 modus B (een grote priem tot pmax^2, resieve p >= 1024 in C); 1 kern naast de nice-10 RSA-100-run.")
pr("# skip P: priemen < P niet gezeefd; frac: fractie van de verwachte overgeslagen logsom (sum 2 log2 p / p) waarmee de drempel wordt verlaagd. Relaties = vol + cykels; 'tot 3024/4624' = kwadratische extrapolatie (vol lineair, cykels kwadratisch).")
for digits, P, grid in ((60, 3000, [(2, 1.0, 1024), (32, 1.0, 1024), (64, 2.0, 1024), (256, 1.0, 1024), (256, 2.0, 1024), (256, 2.5, 1024), (256, 3.0, 1024), (2, 1.0, 4096), (2, 1.0, 16384), (256, 2.5, 4096), (256, 2.5, 16384)]),
                        (66, 3000, [(2, 1.0, 1024), (256, 2.5, 1024), (256, 2.5, 4096), (2, 1.0, 4096)])):
    N, p_, q_ = S.random_semiprime(digits, random.Random(7 + digits))
    pr(f"\n=== {digits} cijfers, N = {N}, {P} polynomen per run, zelfde zaad")
    pr(f"{'skip P':>7}{'frac':>5}{'rs>=':>6}{'idx':>5}{'init':>10}{'kand/poly':>10}{'vol':>5}{'enkel':>6}{'cykels':>7}{'rel':>5} | ms/polynoom: {'zeef+scan':>10}{'resieve':>8}{'verw.':>7}{'wortels':>8}{'rest':>7}{'totaal':>8} | {'rel/s':>7}{'poly->F+24':>11}{'s':>7}{'factor':>7}")
    ref = None
    for skip, frac, fp in grid:
        if time.time() - t0 > 56: pr(f"  skip {skip} frac {frac} rs>={fp} overgeslagen (tijdbudget)"); continue
        ns['SKIP_P'] = skip; ns['SKIP_FRAC'] = frac
        tw0 = time.time(); st = run(N, digits, 'B', 'rs', P, first_p=fp); tw = time.time() - tw0
        n = st['polys']; need = st['F'] + 24; x = extrap(st, need)
        rest = tw - tot(st) - st['t_roots']
        tpp = tw/n
        t_need = x*tw/n
        if ref is None: ref = t_need
        pr(f"{skip:>7}{frac:>5.1f}{fp:>6}{st['skipidx']:>5}{str(st['init'][0])+'->'+str(st['init'][1]):>10}{st['cand']/n:>10.2f}{st['full']:>5}{st['single']:>6}{st['cyc']:>7}{st['rel']:>5} | "
           f"{'':>13}{1e3*st['t_sieve']/n:>10.3f}{1e3*st['t_hits']/n:>8.3f}{1e3*st['t_proc']/n:>7.3f}{1e3*st['t_roots']/n:>8.3f}{1e3*rest/n:>7.3f}{1e3*tpp:>8.3f} | {st['rel']/tw:>7.1f}{x:>11.0f}{t_need:>7.1f}{ref/t_need:>7.2f}"
           + (f"   (verwachte logsom overgeslagen priemen {st['init'][2]:.1f} op schaal {st['scale']:.2f})" if skip > 2 else "   (referentie: alles gezeefd)"))
    pr(f"  F = {st['F']}, M = {st['M']}, L = 2M = {2*st['M']} posities, pmax = {st['pmax']}; resieve-kosten ~ L*(ln ln pmax - ln ln P_rs) = {2*st['M']*(math.log(math.log(st['pmax'])) - math.log(math.log(1024)))/1e3:.0f}k (P_rs=1024), {2*st['M']*(math.log(math.log(st['pmax'])) - math.log(math.log(4096)))/1e3:.0f}k (4096), {2*st['M']*(math.log(math.log(st['pmax'])) - math.log(math.log(16384)))/1e3:.0f}k (16384) byte-lezingen per polynoom")
pr("\nLezing: 'rs>=' = ondergrens van de resieve-pas (priemen eronder via proefdeling in C per kandidaat); 'rest' = polynoomwissel + Python-lus (wall-tijd minus gemeten delen).")
pr("De zeefkern (sieve_block) is ~50 % van de polynoomtijd, de resieve-pas ~20 % (vaste kost L*sum 1/p over p >= P_rs, ook bij 5 kandidaten), de rest ~18 %; de kleine priemen (< 256) kosten in de kern sum L/p ~ L*(ln ln 256 + c) ~ 2,3 L byte-updates tegen ~ 0,9 L voor alle priemen 256..pmax,")
pr("dus overslaan kan de kern tot ~2,5x versnellen als de drempelverlaging niet te veel valse kandidaten maakt; de resieve-pas vangt die kandidaten tegen ~0,1 ms + 1,2 us per kandidaat op.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r25_03.txt', 'w').write('\n'.join(out) + '\n')
