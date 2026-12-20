"""Ronde 22, idee 3: gestructureerde Gauss voor de eigen SIQS-matrix (54 en 60 cijfers). Singletons weg, dan Markowitz-achtige eliminatie van lichte
kolommen (pivot = lichtste rij) met vulcontrole, daarna dichte Python-eliminatie op de rest; vergeleken met de huidige solve(). Bekende techniek
(LaMacchia-Odlyzko 1991, Pomerance-Smith 1992); nieuw is alleen de meting op onze matrix en de extrapolatie naar 100 cijfers."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs as S
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
CAP = {}
orig_solve = S.solve
def capture(rels, F, N):
    CAP['rels'] = rels; CAP['F'] = F; CAP['N'] = N; CAP['fb'] = S.FBG
    t = time.time(); g = orig_solve(rels, F, N); CAP['t_dense'] = time.time() - t; CAP['g'] = g
    return g
S.solve = capture
def rows_of(rels):
    R = []
    for ri, (X, exps, extra) in enumerate(rels):
        row = 0
        for c, e in exps.items():
            if e & 1: row |= 1 << c
        R.append([row, 1 << ri])
    return R
def dense(R):
    """dichte eliminatie zoals S.solve: geeft lijst afhankelijkheden (hist-bitmasks)"""
    piv = {}; deps = []
    for row, hist in R:
        while row:
            lb = row & -row
            if lb in piv:
                pr_, ph = piv[lb]; row ^= pr_; hist ^= ph
            else:
                piv[lb] = (row, hist); break
        if row == 0: deps.append(hist)
    return deps
def factor_from_hist(rels, hist, N, fb):
    X = 1; tot = {}; extra = 1; i = 0; h = hist
    while h:
        if h & 1:
            x, exps, ex = rels[i]; X = X * x % N; extra = extra * ex % N
            for c, e in exps.items(): tot[c] = tot.get(c, 0) + e
        h >>= 1; i += 1
    Y = extra
    for c, e in tot.items():
        if e % 2: return 'FOUT'
        if c == 0: continue
        Y = Y * pow(fb[c - 1], e // 2, N) % N
    if (X * X - Y * Y) % N: return 'FOUT'
    for g in (math.gcd(X - Y, N), math.gcd(X + Y, N)):
        if 1 < g < N: return g
    return None
def structured(R, ncols, maxw=12, fill=1.5, excess=24):
    """R: lijst [row, hist]. Geeft (gereduceerde rijen, statistiek)."""
    t = time.time()
    rows = {i: r for i, r in enumerate(R)}
    cols = {}
    for i, (row, h) in rows.items():
        b = row
        while b:
            lb = b & -b; cols.setdefault(lb, set()).add(i); b ^= lb
    n0, c0 = len(rows), len(cols)
    w0 = sum(bin(r[0]).count('1') for r in rows.values()) / max(1, len(rows))
    # 1. singletons: kolom met gewicht 1 -> rij weg (kan in geen afhankelijkheid zitten)
    def remove_row(i):
        row, h = rows.pop(i); b = row
        while b:
            lb = b & -b; s = cols.get(lb)
            if s is not None:
                s.discard(i)
                if not s: del cols[lb]
            b ^= lb
    changed = True; nsing = 0
    while changed:
        changed = False
        for lb in [c for c, s in cols.items() if len(s) == 1]:
            if lb in cols and len(cols[lb]) == 1:
                remove_row(next(iter(cols[lb]))); nsing += 1; changed = True
    n1, c1 = len(rows), len(cols)
    # 2. lichte kolommen elimineren (gewicht 2..maxw), pivot = lichtste rij; stop als gemiddeld rijgewicht > fill * begin
    nelim = 0; wlim = fill * w0
    while True:
        if len(rows) - len(cols) < excess: break
        light = [(len(s), c) for c, s in cols.items() if len(s) <= maxw]
        if not light: break
        light.sort()
        done_any = False
        for wcol, lb in light:
            if lb not in cols or len(cols[lb]) > maxw: continue
            s = cols[lb]
            if len(rows) - len(cols) < excess: break
            piv = min(s, key=lambda i: bin(rows[i][0]).count('1'))
            prow, phist = rows[piv]
            others = [i for i in s if i != piv]
            for i in others:
                row, h = rows[i]
                # update kolomsets: bits die veranderen
                diff = prow
                b = diff
                while b:
                    cb = b & -b
                    if row & cb: cols[cb].discard(i)
                    else: cols.setdefault(cb, set()).add(i)
                    b ^= cb
                rows[i] = [row ^ prow, h ^ phist]
            # pivotrij en kolom weg
            remove_row(piv)
            if lb in cols: del cols[lb]
            nelim += 1; done_any = True
            if nelim % 50 == 0:
                wavg = sum(bin(r[0]).count('1') for r in rows.values()) / max(1, len(rows))
                if wavg > wlim: break
        wavg = sum(bin(r[0]).count('1') for r in rows.values()) / max(1, len(rows))
        if not done_any or wavg > wlim: break
    n2, c2 = len(rows), len(cols)
    w2 = sum(bin(r[0]).count('1') for r in rows.values()) / max(1, len(rows))
    # 3. overschot inkorten: hou cols + excess rijen (lichtste)
    if len(rows) > len(cols) + excess:
        keep = sorted(rows, key=lambda i: bin(rows[i][0]).count('1'))[:len(cols) + excess]
        rows = {i: rows[i] for i in keep}
    stat = dict(n0=n0, c0=c0, w0=w0, nsing=nsing, n1=n1, c1=c1, nelim=nelim, n2=n2, c2=c2, w2=w2, n3=len(rows), t=time.time() - t)
    return list(rows.values()), stat
pr("# Ronde 22 idee 3: gestructureerde Gauss voor de SIQS-matrix (code/siqs.py), 54 en 60 cijfers; 2 processen naast de nice-10 RSA-100-run")
pr("# stappen: (1) singleton-kolommen -> rij weg; (2) kolommen met gewicht <= 12 elimineren met de lichtste rij als pivot, stop bij vulling > 1,5x; (3) dichte eliminatie (Python-ints) op de rest")
res = {}
for digits in (54, 60):
    if time.time() - t0 > 40: pr("  (tijdbudget: 60 cijfers overgeslagen)"); break
    N, p, qv = S.random_semiprime(digits, random.Random(7 + digits))
    g, info = S.siqs(N, verbose=False, seed=7 + digits)
    rels, F, fb = CAP['rels'], CAP['F'], CAP['fb']
    R = rows_of(rels); ncols = F + 1
    t = time.time(); deps_d = dense([r[:] for r in R]); td = time.time() - t
    t = time.time(); R2, st = structured([r[:] for r in R], ncols); deps_s = dense(R2); ts_total = time.time() - t
    # controle: afhankelijkheden exact (XOR van originele rijen = 0) en factor
    def check(deps):
        ok = 0; fac = None
        for h in deps[:40]:
            x = 0; i = 0; hh = h
            while hh:
                if hh & 1: x ^= R[i][0]
                hh >>= 1; i += 1
            if x == 0: ok += 1
            if fac is None:
                f = factor_from_hist(rels, h, N, fb)
                if f not in (None, 'FOUT'): fac = f
        return ok, fac
    okd, fd = check(deps_d); oks, fs = check(deps_s)
    pr(f"\n=== {digits} cijfers: F = {F}, relaties {len(rels)} (vol {info['fulls']}, gecombineerd {info['combined']}), zeef {info['t_sieve']:.1f} s, solve() {CAP['t_dense']:.2f} s")
    pr(f"  dichte eliminatie: {len(R)} x {ncols}, gem. rijgewicht {st['w0']:.1f}, {td:.2f} s, {len(deps_d)} afhankelijkheden, {okd}/{min(40,len(deps_d))} exact, factor {'ok' if fd in (p, qv) else fd}")
    pr(f"  gestructureerd: singletons {st['nsing']} rijen weg -> {st['n1']} x {st['c1']}; {st['nelim']} lichte kolommen geelimineerd -> {st['n2']} x {st['c2']} (gem. gewicht {st['w2']:.1f}), ingekort tot {st['n3']} rijen; reductie {st['t']:.2f} s")
    pr(f"  dichte eliminatie op de rest: {ts_total - st['t']:.2f} s, {len(deps_s)} afhankelijkheden, {oks}/{min(40,len(deps_s))} exact, factor {'ok' if fs in (p, qv) else fs}; totaal {ts_total:.2f} s tegen {td:.2f} s: factor {td/ts_total:.2f}")
    res[digits] = (len(R), ncols, st['n3'], st['c2'], td, ts_total, st)
pr("\nExtrapolatie naar 100 cijfers (F = 30 000, huidige Gauss ~ 13 min volgens ronde 21.4; dichte kosten ~ rijen x kolommen x rijen / 64 ~ F^3, gemeten F^2,7):")
for digits, (n, c, n3, c2, td, ts, st) in res.items():
    r = c2 / c
    pr(f"  {digits} cijfers: kolommen {c} -> {c2} (x{r:.2f}), rijen {n} -> {n3}; dichte tijd zou met F^2,7 schalen naar x{r**2.7:.2f} -> 100 cijfers ~ {13*r**2.7:.1f} min + reductie (~{st['t']*(30000/c)**1.3:.0f} s lineair-ish); F x2: {84*r**2.7:.0f} min i.p.v. 84")
pr("\nKanttekening: de reductie zelf is Python met sets en loopt ~ F^1,3; de echte winst zit in blok-Lanczos/Wiedemann (O(F^2) ijle vermenigvuldigingen), niet hier geimplementeerd.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r22_03.txt', 'w').write('\n'.join(out) + '\n')
