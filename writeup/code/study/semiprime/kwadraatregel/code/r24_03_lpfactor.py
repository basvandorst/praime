"""Ronde 24, idee 3: LP-factor en zeefdrempel met de C-pijplijn van 23.3 (resieve + verwerking in C), 60 cijfers.
Modus A (een grote priem tot k*pmax), C (dubbele grote priemen, cofactor < (k*pmax)^2) voor k in {3, 10, 30, 100}; modus B (enkel tot pmax^2) als referentie;
zeefdrempel +-2 bits rond de standaard. Maat: relaties/s (vol + cykels via union-find) en de kwadratische extrapolatie tot F + 24 relaties
(vol lineair, cykels kwadratisch in het aantal polynomen), omgerekend naar de zeeffase-factor t.o.v. siqs.py (A/py) en naar 84/100 cijfers.
De run()-functie van r23_03_resieve.py wordt met twee parameters (LPK, THR) herbruikt (bron-patch via inspect)."""
import sys, os, time, math, random, inspect
sys.path.insert(0, 'code')
import r23_03_resieve as R
import siqs as S
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
src = inspect.getsource(R.run)
assert 'LP = min(pmax*pmax, pmax*100)' in src and '- math.log2(thr_bound) - 1.5' in src
src = src.replace('LP = min(pmax*pmax, pmax*100)', 'LP = min(pmax*pmax, int(pmax*LPK))').replace('- math.log2(thr_bound) - 1.5', '- math.log2(thr_bound) - 1.5 + THR')
ns = R.__dict__; ns['LPK'] = 100.0; ns['THR'] = 0.0
exec(compile(src, 'r23_03_run_patched', 'exec'), ns); run = ns['run']
digits = 60; N, p_, q_ = S.random_semiprime(digits, random.Random(7 + digits))
P = 3000
pr(f"# Ronde 24 idee 3: LP-factor k (LP = k*pmax) en zeefdrempel (THR in bits, + = strenger) met de C-pijplijn (resieve, p >= 1024) van 23.3; {digits} cijfers, N = {N}, {P} polynomen per run, zelfde zaad; 1 kern naast de nice-10 RSA-100-run.")
pr("# Modus A: een grote priem < k*pmax; C: cofactor < (k*pmax)^2 (dubbele grote priemen, cofactor gesplitst met rho in C); B: een grote priem tot pmax^2 (k = pmax). Relaties = vol + cykels (union-find op de grote priemen).")
pr(f"\n{'modus':<6}{'k':>6}{'THR':>5}{'kand/poly':>10}{'vol':>5}{'enkel':>6}{'dubbel':>7}{'onbr.':>7}{'cykels':>7}{'rel':>5}{'zeef ms':>8}{'verw ms':>8}{'rel/s':>7}{'poly->3024':>11}{'s->3024':>8}{'factor':>7}")
res = {}
def tot(st): return st['t_sieve'] + st['t_proc'] + st['t_hits']
def extrap(st, need):
    n = st['polys']; al = st['full']/n; be = st['cyc']/n**2
    return (-al + math.sqrt(al*al + 4*be*need))/(2*be) if be > 0 else need/al
# referentie siqs.py-verwerking (A/py)
ns['LPK'] = 100.0; ns['THR'] = 0.0
base = run(N, digits, 'A', 'py', P, first_p=256); tb = base['t_sieve'] + base['t_proc']
need = base['F'] + 24; xb = extrap(base, need); tref = xb*tb/base['polys']
pr(f"{'A/py':<6}{100:>6}{0:>5}{base['cand']/P:>10.2f}{base['full']:>5}{base['single']:>6}{base['dlp']:>7}{base['useless']:>7}{base['cyc']:>7}{base['rel']:>5}{1e3*base['t_sieve']/P:>8.3f}{1e3*base['t_proc']/P:>8.3f}{base['rel']/tb:>7.1f}{xb:>11.0f}{tref:>8.1f}{1.0:>7.2f}   (referentie siqs.py)")
grid = [('A', k, 0.0) for k in (3, 10, 30, 100)] + [('C', k, 0.0) for k in (3, 10, 30, 100)] + [('B', None, t) for t in (-2.0, 0.0, 2.0)]
for mode, k, thr in grid:
    if time.time() - t0 > 50: pr(f"  {mode} k={k} THR={thr} overgeslagen (tijdbudget)"); continue
    ns['LPK'] = float(k) if k else 1e9; ns['THR'] = thr
    st = run(N, digits, mode, 'rs', P, first_p=1024); res[(mode, k, thr)] = st
    tt = tot(st); x = extrap(st, need); t = x*tt/st['polys']
    pr(f"{mode:<6}{(k if k else 'pmax'):>6}{thr:>5.0f}{st['cand']/P:>10.2f}{st['full']:>5}{st['single']:>6}{st['dlp']:>7}{st['useless']:>7}{st['cyc']:>7}{st['rel']:>5}{1e3*st['t_sieve']/P:>8.3f}{1e3*(tt-st['t_sieve'])/P:>8.3f}{st['rel']/tt:>7.1f}{x:>11.0f}{t:>8.1f}{tref/t:>7.2f}")
# drempel rond de beste k voor A en C
for mode in ('A', 'C'):
    cand = [(kk, extrap(res[(m, kk, th)], need)*tot(res[(m, kk, th)])/res[(m, kk, th)]['polys']) for (m, kk, th) in res if m == mode]
    if not cand: continue
    kbest = min(cand, key=lambda c: c[1])[0]
    for thr in (-2.0, 2.0):
        if time.time() - t0 > 54: pr(f"  {mode} k={kbest} THR={thr} overgeslagen (tijdbudget)"); continue
        ns['LPK'] = float(kbest); ns['THR'] = thr
        st = run(N, digits, mode, 'rs', P, first_p=1024); res[(mode, kbest, thr)] = st
        tt = tot(st); x = extrap(st, need); t = x*tt/st['polys']
        pr(f"{mode:<6}{kbest:>6}{thr:>5.0f}{st['cand']/P:>10.2f}{st['full']:>5}{st['single']:>6}{st['dlp']:>7}{st['useless']:>7}{st['cyc']:>7}{st['rel']:>5}{1e3*st['t_sieve']/P:>8.3f}{1e3*(tt-st['t_sieve'])/P:>8.3f}{st['rel']/tt:>7.1f}{x:>11.0f}{t:>8.1f}{tref/t:>7.2f}")
best = min(res, key=lambda key: extrap(res[key], need)*tot(res[key])/res[key]['polys'])
st = res[best]; f = tref/(extrap(st, need)*tot(st)/st['polys'])
pr(f"\nBeste instelling: modus {best[0]}, k = {best[1]}, THR = {best[2]:+.0f} bit: zeeffase-factor {f:.2f} t.o.v. siqs.py (A/py, LP = 100 pmax, standaarddrempel).")
pr(f"Voorspelling met die factor: 84 cijfers zeef 1310 s -> {1310/f:.0f} s; RSA-100 zeef ~11,5 u (gemeten fit 20.6/21.6) -> {11.5/f:.1f} u, plus algebra ~4 min (gestructureerde Gauss 22.3) of ~2,6 min (Lanczos 23.4).")
# diagnose priem-cofactoren
for key in sorted(res):
    st = res[key]
    if 'cstats' in st:
        (tq, tdv, tpr, trh), (cb, cp, cr, cf) = st['cstats']
        pr(f"  C-diagnose {key}: cofactor te groot {cb}, priem-cofactor {cp}, rho-splitsing {cr} (mislukt {cf}); kandidaten {st['cand']}")
pr("Lezing: k verschuift de afweging tussen meer partiële relaties (meer cykels, kwadratisch) en meer onbruikbare kandidaten (elk ~3-6 us in C); de drempel verschuift hoeveel kandidaten de zeef doorlaat.")
pr("Kanttekening: één getal, 3000 polynomen per run (cykels groeien kwadratisch, dus de extrapolatie bevoordeelt runs met veel partiëlen minder dan een volledige run zou doen), timing ±20 % naast de nice-run; de zeefkern zelf is in geen variant anders.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r24_03.txt', 'w').write('\n'.join(out) + '\n')
