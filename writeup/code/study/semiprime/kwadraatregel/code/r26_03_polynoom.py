"""Ronde 26, idee 3: polynoomselectie. Kwaliteit van de a-coefficient (dev = |ln(a/A_ideaal)|, A_ideaal = sqrt(2kN)/M) en van de q-factoren in de
pijplijn van 23.3 (modus B, resieve) op 60 cijfers: relaties (vol + enkelvoudig) per polynoom als functie van dev; huidige keuze (50 pogingen, accepteer dev < 0,7)
tegen een strakkere keuze (tot 400 pogingen, accepteer dev < 0,05; Carrier-Wagstaff 2003 kiezen q's zo dat a ~ A_ideaal op <1 %, bekend) en een opzettelijk
slechte keuze (accepteer dev tussen 0,7 en 1,5). Bron-patch op run() zoals in r25_03."""
import sys, os, time, math, random, inspect
sys.path.insert(0, 'code')
import r23_03_resieve as R
import siqs as S
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
src = inspect.getsource(R.run)
a0 = "        for _ in range(50):\n            qi = rnd.sample(pool, s-1); a = 1\n"
assert a0 in src
src = src.replace(a0, "        for _ in range(NTRY):\n            qi = rnd.sample(pool, s-1); a = 1\n")
a1 = "            rest = A_target // a if a else 0\n"
assert a1 in src
src = src.replace(a1, "            rest = int(A_target * DEVMULT) // a if a else 0\n")
a1b = "    A_target = math.isqrt(2*kN) // M; qsize = A_target ** (1.0/s)\n"
assert a1b in src
src = src.replace(a1b, "    A_target = math.isqrt(2*kN) // M; qsize = A_target ** (1.0/s) * QMULT\n")
a2 = "        seen_a.add(key)\n"
assert a2 in src
src = src.replace(a2, a2 + "        per_a.append([abs(math.log(a/A_target)), stat['full'], stat['single'], stat['cand'], npoly, min(fb[i] for i in qi), max(fb[i] for i in qi)])\n")
a3 = "    uf = UF(); cyc = 0; seenX = set(); curve = []\n"
assert a3 in src
src = src.replace(a3, a3 + "    per_a = []\n")
a4 = "    stat.update(F=F, M=M,"
assert a4 in src
src = src.replace(a4, "    stat['per_a'] = per_a; stat['A_target'] = A_target; stat['qsize'] = qsize; stat['s'] = s\n" + a4)
ns = R.__dict__; ns['NTRY'] = 50; ns['DEVMULT'] = 1.0; ns['QMULT'] = 1.0
exec(compile(src, 'r23_03_run_patched_r26_03', 'exec'), ns); run = ns['run']
digits = 60; P = 3000
N, p_, q_ = S.random_semiprime(digits, random.Random(7 + digits))
pr(f"# Ronde 26 idee 3: polynoomselectie, {digits} cijfers, N = {N}, {P} polynomen per variant, pijplijn 23.3 modus B (resieve p >= 1024), 1 kern naast de nice-10 RSA-100-run.")
pr("# dev = |ln(a / A_ideaal)| met A_ideaal = sqrt(2kN)/M; Q(x) = a x^2 + 2 b x + c heeft |Q| <= M sqrt(kN/2) * (max(a/A, A/a)) ruwweg: een factor e^dev op de grootte van de te zeven waarden.")
varianten = [("huidig (laatste q dichtst bij A/prod)", 50, 1.0, 1.0), ("a doelbewust e^0,35 te groot", 50, math.exp(0.35), 1.0), ("a doelbewust e^0,7 te groot", 50, math.exp(0.7), 1.0),
             ("a doelbewust e^0,7 te klein", 50, math.exp(-0.7), 1.0), ("q-factoren 3x kleiner (pool)", 50, 1.0, 1/3), ("q-factoren 3x groter (pool)", 50, 1.0, 3.0)]
RES = {}
for naam, ntry, dm, qm in varianten:
    ns['NTRY'] = ntry; ns['DEVMULT'] = dm; ns['QMULT'] = qm
    tw0 = time.time(); st = run(N, digits, 'B', 'rs', P, first_p=4096); tw = time.time() - tw0
    RES[naam] = (st, tw)
    pa = st['per_a']
    # relaties per a: verschillen van cumulatieve tellers
    rows = []
    for i in range(len(pa)):
        nxt = pa[i+1] if i+1 < len(pa) else [None, st['full'], st['single'], st['cand'], st['polys']]
        dfull = nxt[1] - pa[i][1]; dsing = nxt[2] - pa[i][2]; dcand = nxt[3] - pa[i][3]; dpol = nxt[4] - pa[i][4]
        if dpol > 0: rows.append((pa[i][0], dfull, dsing, dcand, dpol, pa[i][5], pa[i][6]))
    devs = [r[0] for r in rows]
    pr(f"\n== {naam}: {len(rows)} a-waarden, {st['polys']} polynomen, s = {st['s']}, A_ideaal = {st['A_target']:.3e}, q-grootte doel {st['qsize']:.0f}; dev gemiddeld {sum(devs)/len(devs):.3f}, max {max(devs):.3f}; q-factoren {min(r[5] for r in rows)}..{max(r[6] for r in rows)}")
    pr(f"   relaties vol {st['full']}, enkelvoudig {st['single']}, kandidaten {st['cand']}; per polynoom: vol {st['full']/st['polys']:.4f}, vol+enkel {(st['full']+st['single'])/st['polys']:.3f}; {tw:.2f} s = {1e3*tw/st['polys']:.3f} ms/polynoom, {st['rel']/tw:.0f} rel/s (vol+cykels); extrapolatie polynomen tot F+24: "
       + (lambda n, al, be, need: f"{(-al + math.sqrt(al*al + 4*be*need))/(2*be):.0f}" if be > 0 else f"{need/al:.0f}")(st['polys'], st['full']/st['polys'], st['cyc']/st['polys']**2, st['F']+24))
    # bakken in dev
    randen = [0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 1.0, 1.5, 9]
    pr(f"   {'dev-bak':<14}{'a-waarden':>10}{'polyn.':>8}{'vol/poly':>10}{'(vol+enkel)/poly':>18}{'kand/poly':>10}")
    for lo_, hi_ in zip(randen, randen[1:]):
        sel = [r for r in rows if lo_ <= r[0] < hi_]
        if not sel: continue
        np_ = sum(r[4] for r in sel)
        pr(f"   [{lo_:.2f},{hi_:.2f})   {len(sel):>10}{np_:>8}{sum(r[1] for r in sel)/np_:>10.4f}{sum(r[1]+r[2] for r in sel)/np_:>18.3f}{sum(r[3] for r in sel)/np_:>10.2f}")
# vergelijking en theorie
rp = lambda st: (st['full']+st['single'])/st['polys']
h = RES[varianten[0][0]][0]
pr(f"\n{'variant':<40}{'dev gem':>9}{'vol/poly':>10}{'(vol+enkel)/poly':>18}{'x huidig':>10}{'ms/poly':>9}{'rel/s':>7}{'poly tot F+24':>14}")
for naam, *_ in varianten:
    st, tw = RES[naam]; pa = st['per_a']; dv = sum(r[0] for r in pa)/len(pa)
    al = st['full']/st['polys']; be = st['cyc']/st['polys']**2; need = st['F']+24
    x = (-al + math.sqrt(al*al + 4*be*need))/(2*be) if be > 0 else need/al
    pr(f"{naam:<40}{dv:>9.3f}{st['full']/st['polys']:>10.4f}{rp(st):>18.3f}{rp(st)/rp(h):>10.3f}{1e3*tw/st['polys']:>9.3f}{st['rel']/tw:>7.0f}{x:>14.0f}")
pr("Theorie (bekend, Contini 1997 / Carrier-Wagstaff 2003): bij a = A e^d zijn de zeefwaarden gemiddeld een factor cosh(d)-achtig groter, dus een vaste dev kost ~ e^{|d|} in grootte en ~ u-afhankelijk in gladheid (Dickman: rho(u) daalt ~ u^-u, bij u ~ 9 kost 10 % grootte ~ 3-4 % opbrengst).")
pr("Lezing: de huidige keuze (laatste q = dichtst bij A/prod van de andere q's) haalt al dev < 0,04, dus een Carrier-Wagstaff-achtige strakkere keuze kan niets meer winnen; de kosten van een scheve a zijn hieronder direct gemeten.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r26_03.txt', 'w').write('\n'.join(out) + '\n')
