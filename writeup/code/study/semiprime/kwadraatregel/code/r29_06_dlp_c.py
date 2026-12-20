"""Ronde 29, idee 6: DLP (twee grote priemen) met de C-pijplijn opnieuw, nu op 66 cijfers.
Pijplijn: code/r23_03_resieve.run (resieve + volledige kandidaatverwerking in C, libr23resieve.so) met de patch van 25.2 (libr25dlp.so:
process_all2 = compacte kandidaatlijst + Montgomery-Miller-Rabin met één basis op de cofactor). Modi: A (siqs.py-referentie, LP = 100 pmax), B (één grote
priem tot pmax²), C (cofactor < LP², dubbele grote priemen), C2 (idem met zeefdrempel LP·pmax). Relaties = vol + cykels (union-find in r23_03).
Vraag: wordt DLP netto positief bij 66 cijfers, en zo nee: hoeveel kandidaten per polynoom mag C hoogstens kosten (break-even)?
Kanttekening: de relatie-opbouw-in-C van 28.2 (modus cC in siqs_v2) heeft geen DLP-cykellogica; hier is de kandidaatverwerking al volledig in C,
Python ziet alleen geaccepteerde kandidaten, dus de vergelijking B tegen C is eerlijk voor de zeeffase."""
import sys, os, time, math, random, inspect, ctypes
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import r23_03_resieve as R
import siqs as S
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
RS2 = ctypes.CDLL(os.path.abspath('code/libr25dlp.so'))
I32P = ctypes.POINTER(ctypes.c_int32)
RS2.resieve.argtypes = R.RS.resieve.argtypes
RS2.process_all.argtypes = R.RS.process_all.argtypes; RS2.process_all.restype = ctypes.c_int
RS2.process_all2.argtypes = R.RS.process_all.argtypes + [I32P, ctypes.c_int]; RS2.process_all2.restype = ctypes.c_int
RS2.stats.argtypes = R.RS.stats.argtypes; RS2.stats2.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_long)]
src = inspect.getsource(R.run)
old_call = """                nacc = RS.process_all(cand, nc, M, a_l, b2_l, c_l, primes_c, r1, FIRST, lists, counts, MAXPER, qi_a, len(qi), lp1, lp2,
                                      typ_a, f1_a, f2_a, exps_a, nexp_a, MAXE)
                stat['cand'] += nc
                for ci in range(nc):
                    typ = typ_a[ci]
                    if typ < 0: stat['useless'] += 1; continue"""
new_call = """                if COMPACT:
                    nacc = RS2.process_all2(cand, nc, M, a_l, b2_l, c_l, primes_c, r1, FIRST, lists, counts, MAXPER, qi_a, len(qi), lp1, lp2,
                                      typ_a, f1_a, f2_a, exps_a, nexp_a, MAXE, acc_a, MRFAST)
                    stat['useless'] += nc - nacc; lus = [acc_a[ii] for ii in range(nacc)]
                else:
                    nacc = RS2.process_all(cand, nc, M, a_l, b2_l, c_l, primes_c, r1, FIRST, lists, counts, MAXPER, qi_a, len(qi), lp1, lp2,
                                      typ_a, f1_a, f2_a, exps_a, nexp_a, MAXE); lus = range(nc)
                stat['cand'] += nc
                for ci in lus:
                    typ = typ_a[ci]
                    if typ < 0: stat['useless'] += 1; continue"""
assert old_call in src
src = src.replace(old_call, new_call)
src = src.replace("qi_a = (ctypes.c_int32 * 32)()", "qi_a = (ctypes.c_int32 * 32)(); acc_a = (ctypes.c_int32 * MAXC)()")
src = src.replace("                RS.resieve(cand, nc, mark, L, primes_c, r1, r2, F, FIRST, M, lists, counts, MAXPER)",
                  "                if nc: RS2.resieve(cand, nc, mark, L, primes_c, r1, r2, F, FIRST, M, lists, counts, MAXPER)")
src = src.replace("td = (ctypes.c_double * 4)(); cc = (ctypes.c_long * 4)(); RS.stats(td, cc)",
                  "td = (ctypes.c_double * 4)(); cc = (ctypes.c_long * 4)(); RS2.stats(td, cc); tm = (ctypes.c_double * 1)(); cm = (ctypes.c_long * 1)(); RS2.stats2(tm, cm); stat['mr'] = (tm[0], cm[0])")
ns = R.__dict__; ns['RS2'] = RS2; ns['COMPACT'] = 1; ns['MRFAST'] = 1
exec(compile(src, 'r23_03_run_patched_r29', 'exec'), ns); run = ns['run']
digits = 66; N, p_, q_ = S.random_semiprime(digits, random.Random(7 + digits)); P = 10000
pr(f"# Ronde 29 idee 6: DLP met de C-pijplijn op {digits} cijfers, N = {N}; {P} polynomen per modus, zelfde zaad; 1 kern naast de nice-10 RSA-100-run en agent A.")
pr("# Pijplijn 23.3 + 25.2: resieve, kandidaatverwerking, compacte lijst en Montgomery-Miller-Rabin (één basis) in C; Python ziet alleen geaccepteerde kandidaten.")
pr("# Modi: A = siqs.py-verwerking (LP = 100 pmax, referentie); B = één grote priem tot pmax²; C = cofactor < LP² (DLP); C2 = C met zeefdrempel LP·pmax. Relaties = vol + cykels (union-find).")
def tot(st, rs=True): return st['t_sieve'] + st['t_proc'] + (st['t_hits'] if rs else 0)
def extrap(st, need):
    n = st['polys']; al = st['full']/n; be = st['cyc']/n**2
    return (-al + math.sqrt(al*al + 4*be*need))/(2*be) if be > 0 else need/al
res = {}
base = run(N, digits, 'A', 'py', P, first_p=256); tb = base['t_sieve'] + base['t_proc']
need = base['F'] + 24; xb = extrap(base, need); tref = xb*tb/base['polys']
pr(f"\nF = {base['F']}, M = {base['M']}, pmax = {base['pmax']}, LP = {base['LP']}; doel {need} relaties.")
pr(f"\n{'modus':<5}{'kand/poly':>10}{'vol':>5}{'enkel':>6}{'dubbel':>7}{'onbr.':>7}{'cykels':>7}{'rel':>5}{'zeef ms':>8}{'verw ms':>8}{'us/kand':>8}{'rel/s':>7}{'poly->doel':>11}{'s->doel':>8}{'factor':>7}")
pr(f"{'A':<5}{base['cand']/P:>10.2f}{base['full']:>5}{base['single']:>6}{base['dlp']:>7}{base['useless']:>7}{base['cyc']:>7}{base['rel']:>5}{1e3*base['t_sieve']/P:>8.3f}{1e3*base['t_proc']/P:>8.3f}{1e6*base['t_proc']/max(1,base['cand']):>8.1f}{base['rel']/tb:>7.1f}{xb:>11.0f}{tref:>8.1f}{1.0:>7.2f}   (siqs.py-referentie)")
for mode in ('B', 'C', 'C2'):
    if time.time() - t0 > 50: pr(f"  {mode} overgeslagen (tijdbudget)"); continue
    st = run(N, digits, mode, 'rs', P, first_p=1024); res[mode] = st
    tt = tot(st); x = extrap(st, need); t = x*tt/st['polys']
    pr(f"{mode:<5}{st['cand']/P:>10.2f}{st['full']:>5}{st['single']:>6}{st['dlp']:>7}{st['useless']:>7}{st['cyc']:>7}{st['rel']:>5}{1e3*st['t_sieve']/P:>8.3f}{1e3*(tt-st['t_sieve'])/P:>8.3f}{1e6*(tt-st['t_sieve']-st['t_hits'])/max(1,st['cand']):>8.1f}{st['rel']/tt:>7.1f}{x:>11.0f}{t:>8.1f}{tref/t:>7.2f}")
    (tq, tdv, tpr, trh), (cb, cp, cr, cf) = st['cstats']; n = max(1, st['cand'])
    extra = f"; MR {1e6*st['mr'][0]/max(1,st['mr'][1]):.2f} us per toets ({st['mr'][1]} toetsen)" if st.get('mr') and st['mr'][1] else ''
    pr(f"      C-kosten per kandidaat: Q {1e6*tq/n:.2f} us, deling {1e6*tdv/n:.2f} us, priemtest {1e6*tpr/n:.2f} us ({cp} priem-cofactoren = {100*cp/n:.0f} %), rho {1e6*trh/n:.2f} us ({cr} splitsingen, {cf} mislukt); resieve {1e3*st['t_hits']/P:.3f} ms/poly{extra}; controle {st['checked']} relaties, fout {st['bad']}")
# break-even
if 'B' in res and 'C' in res:
    B, C = res['B'], res['C']
    tB = extrap(B, need) * tot(B) / B['polys']; nC = extrap(C, need); tz = tot(C) - (tot(C) - C['t_sieve'] - C['t_hits'])   # zeef + resieve per run
    per_poly_sieve = tz / C['polys']; per_cand = (tot(C) - C['t_sieve'] - C['t_hits']) / max(1, C['cand'])
    k_star = (tB / nC - per_poly_sieve) / per_cand
    pr(f"\nBreak-even voor C tegen B: B haalt {need} relaties in {tB:.1f} s; C heeft daarvoor {nC:.0f} polynomen nodig met zeef+resieve {1e3*per_poly_sieve:.3f} ms/polynoom en {1e6*per_cand:.2f} us per kandidaat;")
    pr(f"  C wint pas als het aantal kandidaten per polynoom onder {k_star:.1f} ligt (gemeten {C['cand']/C['polys']:.1f}); bij C2 (strengere drempel) {res['C2']['cand']/res['C2']['polys']:.1f} kandidaten." if 'C2' in res else f"  C wint pas onder {k_star:.1f} kandidaten per polynoom (gemeten {C['cand']/C['polys']:.1f}).")
    # kwadratische opbrengst: cykels per poly² en vol per poly
    for m in ('B', 'C', 'C2'):
        if m in res:
            st = res[m]; n = st['polys']; pr(f"  {m}: vol/polynoom {st['full']/n:.4f}, cykels/polynoom² {st['cyc']/n**2:.3e}, verwerking {1e3*(tot(st)-st['t_sieve'])/n:.3f} ms/polynoom van {1e3*tot(st)/n:.3f} ms")
    best = min(res, key=lambda m: extrap(res[m], need)*tot(res[m])/res[m]['polys']); st = res[best]; f = tref/(extrap(st, need)*tot(st)/st['polys'])
    pr(f"\nBeste modus: {best} met zeeffase-factor {f:.2f} t.o.v. siqs.py-verwerking (A); RSA-100: alleen de verhouding C/B is hier relevant: {(extrap(B, need)*tot(B)/B['polys'])/(extrap(C, need)*tot(C)/C['polys']):.2f} (C2: {(extrap(B, need)*tot(B)/B['polys'])/(extrap(res['C2'], need)*tot(res['C2'])/res['C2']['polys']):.2f}).")
pr("Kanttekeningen: één getal, 10 000 polynomen per modus, 1 kern gedeeld met de nice-run en agent A (±20 %); cykels groeien kwadratisch, dus bij de volledige run (~10× meer polynomen) wegen de cykels van C zwaarder dan hier; dit is de bekende afweging van Lenstra–Manasse (1994).")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r29_06.txt', 'w').write('\n'.join(out) + '\n')
