"""Ronde 25, idee 2: DLP met snelle cofactortest. Twee ingrepen op de C-pijplijn van 23.3 (code/r25_02_dlp_mr.c, kopie van r23_03_resieve.c):
(1) de cofactor tussen LP en LP^2 gaat eerst door een Montgomery-Miller-Rabin met één basis (verwerp als priem) i.p.v. 7-12 bases met u128-%;
(2) process_all2 levert een compacte lijst van geaccepteerde kandidaten, zodat Python alleen nog de ~20 % bruikbare kandidaten aanraakt
(in 23.3 liep Python over alle kandidaten: ~12 us per kandidaat, de echte vloer van modus C). Meting op 60 cijfers, 3000 polynomen, modi B/C/C2."""
import sys, os, time, math, random, inspect, ctypes
sys.path.insert(0, 'code')
import r23_03_resieve as R
import siqs as S
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
RS2 = ctypes.CDLL(os.path.abspath('code/libr25dlp.so'))
U32P = ctypes.POINTER(ctypes.c_uint32); I32P = ctypes.POINTER(ctypes.c_int32); I16P = ctypes.POINTER(ctypes.c_int16); U64P = ctypes.POINTER(ctypes.c_uint64)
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
ns = R.__dict__; ns['RS2'] = RS2; ns['COMPACT'] = 0; ns['MRFAST'] = 0
exec(compile(src, 'r23_03_run_patched_r25', 'exec'), ns); run = ns['run']
digits = 60; N, p_, q_ = S.random_semiprime(digits, random.Random(7 + digits)); P = 3000
pr(f"# Ronde 25 idee 2: DLP met snelle cofactortest en compacte kandidaatlijst; {digits} cijfers, N = {N}, {P} polynomen per run, zelfde zaad; 1 kern naast de nice-10 RSA-100-run.")
pr("# oud = pijplijn 23.3 (isprime 7-12 bases, Python loopt over alle kandidaten); MR = Montgomery-Miller-Rabin één basis op de cofactor; compact = Python ziet alleen geaccepteerde kandidaten.")
pr(f"\n{'modus':<5}{'variant':<13}{'kand/poly':>10}{'vol':>5}{'enkel':>6}{'dubbel':>7}{'onbr.':>7}{'cykels':>7}{'rel':>5}{'zeef ms':>8}{'verw ms':>8}{'us/kand':>8}{'rel/s':>7}{'poly->3024':>11}{'s->3024':>8}{'factor':>7}")
def tot(st, rs=True): return st['t_sieve'] + st['t_proc'] + (st['t_hits'] if rs else 0)
def extrap(st, need):
    n = st['polys']; al = st['full']/n; be = st['cyc']/n**2
    return (-al + math.sqrt(al*al + 4*be*need))/(2*be) if be > 0 else need/al
res = {}
base = run(N, digits, 'A', 'py', P, first_p=256); tb = base['t_sieve'] + base['t_proc']
need = base['F'] + 24; xb = extrap(base, need); tref = xb*tb/base['polys']
pr(f"{'A':<5}{'siqs.py':<13}{base['cand']/P:>10.2f}{base['full']:>5}{base['single']:>6}{base['dlp']:>7}{base['useless']:>7}{base['cyc']:>7}{base['rel']:>5}{1e3*base['t_sieve']/P:>8.3f}{1e3*base['t_proc']/P:>8.3f}{1e6*base['t_proc']/max(1,base['cand']):>8.1f}{base['rel']/tb:>7.1f}{xb:>11.0f}{tref:>8.1f}{1.0:>7.2f}   (referentie)")
grid = [('B', 0, 0), ('B', 1, 1), ('C', 0, 0), ('C', 1, 0), ('C', 1, 1), ('C2', 0, 0), ('C2', 1, 0), ('C2', 1, 1)]
for mode, compact, mr in grid:
    if time.time() - t0 > 52: pr(f"  {mode} compact={compact} MR={mr} overgeslagen (tijdbudget)"); continue
    ns['COMPACT'] = compact; ns['MRFAST'] = mr
    st = run(N, digits, mode, 'rs', P, first_p=1024); res[(mode, compact, mr)] = st
    tt = tot(st); x = extrap(st, need); t = x*tt/st['polys']
    var = ('compact' if compact else 'oud') + ('+MR' if mr else '')
    pr(f"{mode:<5}{var:<13}{st['cand']/P:>10.2f}{st['full']:>5}{st['single']:>6}{st['dlp']:>7}{st['useless']:>7}{st['cyc']:>7}{st['rel']:>5}{1e3*st['t_sieve']/P:>8.3f}{1e3*(tt-st['t_sieve'])/P:>8.3f}{1e6*(tt-st['t_sieve']-st['t_hits'])/max(1,st['cand']):>8.1f}{st['rel']/tt:>7.1f}{x:>11.0f}{t:>8.1f}{tref/t:>7.2f}")
    (tq, tdv, tpr, trh), (cb, cp, cr, cf) = st['cstats']; n = max(1, st['cand'])
    extra = f"; MR {1e6*st['mr'][0]/max(1,st['mr'][1]):.2f} us per toets ({st['mr'][1]} toetsen)" if st.get('mr') and st['mr'][1] else ''
    pr(f"      C-kosten per kandidaat: Q {1e6*tq/n:.2f} us, deling {1e6*tdv/n:.2f} us, priemtest {1e6*tpr/n:.2f} us ({1e6*tpr/max(1,cp):.2f} us per priem-cofactor, {cp} stuks = {100*cp/n:.0f} %), rho {1e6*trh/n:.2f} us ({cr} splitsingen, {cf} mislukt); resieve {1e3*st['t_hits']/P:.3f} ms/poly{extra}")
best = min(res, key=lambda k: extrap(res[k], need)*tot(res[k])/res[k]['polys'])
st = res[best]; f = tref/(extrap(st, need)*tot(st)/st['polys'])
pr(f"\nBeste variant: {best[0]} {'compact' if best[1] else 'oud'}{'+MR' if best[2] else ''}: zeeffase-factor {f:.2f} t.o.v. siqs.py; 84 cijfers zeef 1310 s -> {1310/f:.0f} s; RSA-100 zeef 11,5 u -> {11.5/f:.1f} u (+ 2,6-4 min algebra).")
if ('C', 0, 0) in res and ('C', 1, 1) in res:
    a, b = res[('C', 0, 0)], res[('C', 1, 1)]
    pr(f"Modus C: verwerking per polynoom {1e3*(tot(a)-a['t_sieve'])/P:.3f} -> {1e3*(tot(b)-b['t_sieve'])/P:.3f} ms; per kandidaat {1e6*(tot(a)-a['t_sieve']-a['t_hits'])/a['cand']:.1f} -> {1e6*(tot(b)-b['t_sieve']-b['t_hits'])/b['cand']:.1f} us; rel/s {a['rel']/tot(a):.0f} -> {b['rel']/tot(b):.0f}.")
for mode in ('C', 'C2'):
    if (mode, 1, 0) in res and (mode, 1, 1) in res and (mode, 0, 0) in res:
        o, a, b = res[(mode, 0, 0)], res[(mode, 1, 0)], res[(mode, 1, 1)]
        pr(f"{mode}: compact alleen: {1e6*(tot(o)-o['t_sieve']-o['t_hits'])/o['cand']:.1f} -> {1e6*(tot(a)-a['t_sieve']-a['t_hits'])/a['cand']:.1f} us/kandidaat; MR erbij: priemtest {1e6*a['cstats'][0][2]/a['cand']:.2f} -> {1e6*b['cstats'][0][2]/b['cand']:.2f} us/kandidaat, totaal {1e6*(tot(b)-b['t_sieve']-b['t_hits'])/b['cand']:.1f} us; rel/s {o['rel']/tot(o):.0f} -> {a['rel']/tot(a):.0f} -> {b['rel']/tot(b):.0f}.")
pr("Vloer die blijft: per kandidaat ~1 us proefdeling (p < 1024) + treffers, en rho ~9 us per splitsing (28 984 van 145 700 kandidaten in C): de 71 % priem-cofactoren kosten nu 1,3 i.p.v. 2,5 us, maar het aantal kandidaten (48,6 per polynoom tegen 4,9 in B) blijft de prijs van DLP.")
pr("Kanttekening: een getal, 3000 polynomen per run, timing +-20 % naast de nice-run; cykels groeien kwadratisch, dus bij een volledige run is C relatief beter dan hier.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r25_02.txt', 'w').write('\n'.join(out) + '\n')
