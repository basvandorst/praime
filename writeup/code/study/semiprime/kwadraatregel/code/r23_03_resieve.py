"""Ronde 23, idee 3: resieving in C (code/libr23resieve.so) tegen hits() + Python-verwerking (siqs.py) en de C-scan van 22.4,
op 60 cijfers, modi A (LP = 100 pmax), B (enkelvoudig tot pmax^2), C (cofactor < LP^2, dubbele grote priemen), C2 (strengere drempel).
Variant 'rs': tweede zeefpas registreert per kandidaat de delende priemen, en de hele kandidaatverwerking (Q = a x^2 + 2bx + c in limbs,
proefdeling, classificatie) gebeurt in C; Python ziet alleen de geaccepteerde kandidaten."""
import sys, os, time, math, random, ctypes
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import siqs as S
from r14_common import miller_rabin, priemen
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIB = S.LIB
SC = ctypes.CDLL(os.path.abspath('code/libr22scan.so'))
RS = ctypes.CDLL(os.path.abspath('code/libr23resieve.so'))
U32P = ctypes.POINTER(ctypes.c_uint32); I32P = ctypes.POINTER(ctypes.c_int32); I16P = ctypes.POINTER(ctypes.c_int16); U64P = ctypes.POINTER(ctypes.c_uint64)
SC.process.argtypes = [U32P, ctypes.c_int, I32P, I32P, ctypes.c_int, I32P, ctypes.POINTER(ctypes.c_int), ctypes.c_uint64, ctypes.c_uint64, U64P]
SC.process.restype = ctypes.c_int
RS.resieve.argtypes = [I32P, ctypes.c_int, I16P, ctypes.c_int, I32P, I32P, I32P, ctypes.c_int, ctypes.c_int, ctypes.c_int, I32P, I32P, ctypes.c_int]
RS.process_all.argtypes = [I32P, ctypes.c_int, ctypes.c_int, U32P, U32P, U32P, I32P, I32P, ctypes.c_int, I32P, I32P, ctypes.c_int, I32P, ctypes.c_int,
                           ctypes.c_uint64, ctypes.c_uint64, I32P, U64P, U64P, I32P, I32P, ctypes.c_int]
RS.process_all.restype = ctypes.c_int
RS.stats.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_long)]
NL = 20
def limbs(v, arr):
    ctypes.memmove(arr, v.to_bytes(4*NL, 'little', signed=True), 4*NL)
def rho_split(n):
    for c in (1, 2, 3, 5):
        y, r, q, g = 2, 1, 1, 1; x = ys = y
        while g == 1:
            x = y
            for _ in range(r): y = (y*y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y*y + c) % n; q = q * abs(x - y) % n
                g = math.gcd(q, n); k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys*ys + c) % n; g = math.gcd(abs(x - ys), n)
        if 1 < g < n: return g
    return None
class UF:
    def __init__(s): s.p = {}
    def find(s, x):
        s.p.setdefault(x, x)
        while s.p[x] != x: s.p[x] = s.p[s.p[x]]; x = s.p[x]
        return x
    def union(s, a, b):
        ra, rb = s.find(a), s.find(b)
        if ra == rb: return True
        s.p[ra] = rb; return False
def run(N, digits, mode, variant, P, sd=7, check=True, first_p=256):
    F, M, s = S.params(digits)
    smallp = priemen(5000); k = S.knuth_schroeppel(N, smallp); kN = k*N
    fb, tsq = S.factor_base(kN, F); F = len(fb); pmax = fb[-1]
    LP = min(pmax*pmax, pmax*100)
    lp1, lp2 = {'A': (LP, LP), 'B': (pmax*pmax, pmax*pmax), 'C': (LP, LP*LP), 'C2': (LP, LP*LP)}[mode]
    thr_bound = LP*pmax if mode == 'C2' else lp2
    rnd = random.Random(sd*1000)
    primes_c = (ctypes.c_int32 * F)(*fb); logs = (ctypes.c_uint8 * F)()
    thr_log2 = math.log2(M) + 0.5*math.log2(kN) - math.log2(thr_bound) - 1.5
    scale = min(1.0, 118.0/thr_log2)
    for i, p in enumerate(fb): logs[i] = max(1, int(round(math.log2(p)*scale)))
    thr = int(round(thr_log2*scale)); init = 128 - thr
    r1 = (ctypes.c_int32 * F)(); r2 = (ctypes.c_int32 * F)(); L = 2*M; Sv = (ctypes.c_uint8 * L)()
    MAXC = 4096; cand = (ctypes.c_int32 * MAXC)(); MAXH = 64; hit = (ctypes.c_int32 * MAXH)()
    idxbuf = (ctypes.c_int32 * 128)(); expbuf = (ctypes.c_int32 * 256)(); nexp1 = ctypes.c_int(); cof = (ctypes.c_uint64 * 3)(); limb16 = (ctypes.c_uint32 * 16)()
    # resieve-buffers
    FIRST = sum(1 for p in fb if p < first_p); MAXPER = 48; MAXE = 64
    mark = (ctypes.c_int16 * L)(); ctypes.memset(mark, 0xff, 2*L)
    lists = (ctypes.c_int32 * (MAXC*MAXPER))(); counts = (ctypes.c_int32 * MAXC)()
    a_l = (ctypes.c_uint32 * NL)(); b2_l = (ctypes.c_uint32 * NL)(); c_l = (ctypes.c_uint32 * NL)()
    typ_a = (ctypes.c_int32 * MAXC)(); f1_a = (ctypes.c_uint64 * MAXC)(); f2_a = (ctypes.c_uint64 * MAXC)()
    exps_a = (ctypes.c_int32 * (MAXC*2*MAXE))(); nexp_a = (ctypes.c_int32 * MAXC)(); qi_a = (ctypes.c_int32 * 32)()
    A_target = math.isqrt(2*kN) // M; qsize = A_target ** (1.0/s)
    while qsize > pmax/2 and s < 20: s += 1; qsize = A_target ** (1.0/s)
    fac = 2.0
    while True:
        pool = [i for i in range(6, F) if qsize/fac < fb[i] < qsize*fac and tsq[i] != 0]
        if len(pool) >= s + 6 or fac > 64: break
        fac *= 1.5
    if len(pool) < s + 6: pool = list(range(6, min(F, 6 + 4*s + 6)))
    seen_a = set(); npoly = 0
    stat = dict(cand=0, full=0, single=0, dlp=0, useless=0, t_sieve=0.0, t_hits=0.0, t_proc=0.0, bad=0, checked=0)
    uf = UF(); cyc = 0; seenX = set(); curve = []
    while npoly < P:
        best = None
        for _ in range(50):
            qi = rnd.sample(pool, s-1); a = 1
            for i in qi: a *= fb[i]
            rest = A_target // a if a else 0
            j = min(range(6, F), key=lambda i: abs(fb[i]-rest) if (i not in qi and tsq[i] != 0 and fb[i] > 60) else 1 << 62)
            if tsq[j] == 0 or fb[j] <= 60: continue
            dev = abs(math.log(fb[j]*a/A_target))
            if best is None or dev < best[0]: best = (dev, list(qi) + [j], a*fb[j])
            if dev < 0.7: qi.append(j); a *= fb[j]; break
        else:
            if best is None: continue
            qi, a = best[1], best[2]
        key = tuple(sorted(qi))
        if key in seen_a: continue
        seen_a.add(key)
        B = []
        for i in qi:
            q = fb[i]; aq = a // q; g = tsq[i]*pow(aq, -1, q) % q
            if g > q//2: g = q - g
            B.append(aq*g)
        b = sum(B); ainv = [0]*F; d_arrays = []
        for i in range(F):
            p = fb[i]
            if i in qi or p == 2 or a % p == 0: r1[i] = -1; r2[i] = -1
            else:
                ai = pow(a % p, -1, p); ainv[i] = ai; bm = b % p
                r1[i] = (tsq[i]-bm)*ai % p; r2[i] = (-tsq[i]-bm)*ai % p
        for Bl in B:
            arr = (ctypes.c_int32 * F)()
            for i in range(F):
                if r1[i] >= 0: arr[i] = (2*Bl % fb[i])*ainv[i] % fb[i]
            d_arrays.append(arr)
        for h, i in enumerate(qi): qi_a[h] = i
        limbs(a, a_l)
        npol = 1 << (s-1)
        for ip in range(npol):
            if ip > 0:
                v = (ip & -ip).bit_length() - 1; sign = 1 if (ip >> (v+1)) & 1 else -1
                b = b + 2*sign*B[v]; LIB.update_roots(r1, r2, d_arrays[v], primes_c, F, sign)
            t1 = time.time()
            LIB.sieve_block(Sv, L, primes_c, logs, r1, r2, F, 1, M, init)
            nc = LIB.scan_block(Sv, L, cand, MAXC)
            t2 = time.time(); stat['t_sieve'] += t2 - t1
            if variant == 'rs':
                RS.resieve(cand, nc, mark, L, primes_c, r1, r2, F, FIRST, M, lists, counts, MAXPER)
                c = (b*b - kN) // a
                limbs(2*b, b2_l); limbs(c, c_l)
                t3 = time.time(); stat['t_hits'] += t3 - t2
                nacc = RS.process_all(cand, nc, M, a_l, b2_l, c_l, primes_c, r1, FIRST, lists, counts, MAXPER, qi_a, len(qi), lp1, lp2,
                                      typ_a, f1_a, f2_a, exps_a, nexp_a, MAXE)
                stat['cand'] += nc
                for ci in range(nc):
                    typ = typ_a[ci]
                    if typ < 0: stat['useless'] += 1; continue
                    x = cand[ci] - M; X = (a*x + b) % N
                    if X in seenX: stat['useless'] += 1; continue
                    seenX.add(X)
                    f1, f2 = f1_a[ci], f2_a[ci]
                    if check and stat['checked'] < 200:
                        # controle: product van de gevonden factoren = |Q|
                        Q = ((a*x + b)**2 - kN)//a; v = 1; base = ci*2*MAXE
                        for e in range(nexp_a[ci]):
                            idx, cnt = exps_a[base + 2*e], exps_a[base + 2*e + 1]
                            v *= (-1 if idx == -1 else fb[idx])**cnt
                        v *= (f1 if typ >= 1 else 1) * (f2 if typ == 2 else 1)
                        stat['checked'] += 1
                        if v != Q: stat['bad'] += 1
                    if typ == 0: stat['full'] += 1
                    elif typ == 1:
                        stat['single'] += 1
                        if uf.union(1, f1): cyc += 1
                    else:
                        stat['dlp'] += 1
                        if uf.union(f1, f2): cyc += 1
                stat['t_proc'] += time.time() - t3
            else:
                for ci in range(nc):
                    j = cand[ci]; x = j - M; axb = a*x + b; Qa = axb*axb - kN; Q = Qa // a
                    if Q == 0: continue
                    stat['cand'] += 1
                    if Q < 0: Q = -Q
                    X = axb % N
                    th = time.time()
                    nh = LIB.hits(j, primes_c, r1, r2, F, M, hit, MAXH)
                    stat['t_hits'] += time.time() - th
                    if variant == 'py':
                        while Q % 2 == 0: Q //= 2
                        for hi_ in range(nh):
                            p = fb[hit[hi_]]
                            while Q % p == 0: Q //= p
                        for i in qi:
                            p = fb[i]
                            while Q % p == 0: Q //= p
                        if Q == 1: typ, f1, f2 = 0, 0, 0
                        elif Q < lp1: typ, f1, f2 = 1, Q, 0
                        elif Q >= lp2 or miller_rabin(Q, 10): typ = -1
                        else:
                            g = rho_split(Q)
                            if g is None: typ = -1
                            else:
                                h = Q // g
                                if g < lp1 and h < lp1: typ, f1, f2 = 2, min(g, h), max(g, h)
                                else: typ = -1
                    else:
                        n_idx = 0; idxbuf[n_idx] = 0; n_idx += 1
                        for hi_ in range(nh): idxbuf[n_idx] = hit[hi_]; n_idx += 1
                        for i in qi: idxbuf[n_idx] = i; n_idx += 1
                        bts = Q.to_bytes(64, 'little'); nl = (Q.bit_length() + 31) // 32
                        ctypes.memmove(limb16, bts, 4*nl)
                        SC.process(limb16, nl, primes_c, idxbuf, n_idx, expbuf, ctypes.byref(nexp1), lp1, lp2, cof)
                        typ = ctypes.c_int64(cof[0]).value; f1, f2 = cof[1], cof[2]
                    if X in seenX: typ = -1
                    else: seenX.add(X)
                    if typ == 0: stat['full'] += 1
                    elif typ == 1:
                        stat['single'] += 1
                        if uf.union(1, f1): cyc += 1
                    elif typ == 2:
                        stat['dlp'] += 1
                        if uf.union(f1, f2): cyc += 1
                    else: stat['useless'] += 1
                stat['t_proc'] += time.time() - t2
            npoly += 1
            if npoly % 500 == 0: curve.append((npoly, stat['full'], cyc))
            if npoly >= P: break
    if variant == 'rs':
        td = (ctypes.c_double * 4)(); cc = (ctypes.c_long * 4)(); RS.stats(td, cc)
        stat['cstats'] = (list(td), list(cc))
    stat.update(F=F, M=M, pmax=pmax, LP=LP, lp1=lp1, lp2=lp2, polys=npoly, cyc=cyc, rel=stat['full'] + cyc, curve=curve, first=FIRST, first_p=first_p)
    return stat
if __name__ == '__main__':
    digits = 60
    N, p, qv = S.random_semiprime(digits, random.Random(7 + digits))
    pr(f"# Ronde 23 idee 3: resieving in C tegen hits()+Python (siqs.py) en de C-scan van 22.4; {digits} cijfers, N = {N}; 1 kern naast de nice-10 RSA-100-run; zelfde zaad per modus")
    pr("# modi: A LP = 100 pmax; B enkelvoudig tot pmax^2; C cofactor < LP^2 (dubbele grote priemen); C2 = C met zeefdrempel LP*pmax. Varianten: py = siqs.py-verwerking; c = hits() + C-deling (22.4); rs = resieve + alles in C")
    pr("# rs: tweede zeefpas over de priemen met index >= first (p >= 256) registreert treffers per kandidaat; priemen < 256 via proefdeling in C; Python ziet alleen geaccepteerde kandidaten. Eerste 200 geaccepteerde relaties per run exact gecontroleerd (product factoren = |Q|).")
    P = 3000; R = {}
    for mode, var, fp in (('A','py',256), ('A','c',256), ('A','rs',1024), ('B','rs',1024), ('C','py',256), ('C','c',256), ('C','rs',256), ('C','rs',1024), ('C','rs',4096), ('C2','c',256), ('C2','rs',1024)):
        if time.time() - t0 > 54: pr(f"  {mode}/{var} overgeslagen (tijdbudget)"); continue
        st = run(N, digits, mode, var, P, first_p=fp); R[(mode, var + (f"{fp}" if var == 'rs' else ''))] = st
        var = var + (f"{fp}" if var == 'rs' else '')
        rs = var.startswith('rs')
        tt = st['t_sieve'] + st['t_proc'] + (st['t_hits'] if rs else 0)
        extra = f"resieve (p >= {st['first_p']}) {st['t_hits']:.2f} s ({1e3*st['t_hits']/st['polys']:.3f} ms/polynoom), C-verwerking + Python-nawerk {st['t_proc']:.2f} s" if rs else f"hits() {st['t_hits']:.2f} s, verwerking {st['t_proc']:.2f} s"
        pr(f"\n=== modus {mode} / {var}: {st['polys']} polynomen; zeef+scan {st['t_sieve']:.2f} s, {extra}, totaal {tt:.2f} s; per kandidaat {1e6*(tt-st['t_sieve'])/max(1,st['cand']):.1f} us" + (f"; controle {st['checked']} relaties, fout {st['bad']}" if rs else ''))
        if rs:
            (tq, tdv, tpr, trh), (cb, cp, cr, cf) = st['cstats']; n = max(1, st['cand'])
            pr(f"  C-kosten per kandidaat: Q uit limbs {1e6*tq/n:.2f} us, proefdeling+treffers {1e6*tdv/n:.2f} us, priemtest {1e6*tpr/n:.2f} us, rho {1e6*trh/n:.2f} us; cofactor te groot {cb}, priem {cp}, rho {cr} (mislukt {cf})")
        pr(f"  kandidaten {st['cand']} ({st['cand']/st['polys']:.2f}/polynoom): vol {st['full']}, enkel {st['single']}, dubbel {st['dlp']}, onbruikbaar {st['useless']}; relaties = vol + cykels = {st['full']} + {st['cyc']} = {st['rel']} -> {st['rel']/tt:.1f} rel/s")
    pr("\nSamenvatting (relaties per seconde, 1 kern) en zeeffase-extrapolatie tot F + 24 relaties (vol lineair, cykels kwadratisch in het aantal polynomen):")
    def tot(st, var): return st['t_sieve'] + st['t_proc'] + (st['t_hits'] if var.startswith('rs') else 0)
    def extrap(st, need):
        n = st['polys']; al = st['full']/n; be = st['cyc']/n**2
        return (-al + math.sqrt(al*al + 4*be*need))/(2*be) if be > 0 else need/al
    base = R.get(('A','py'))
    if base:
        need = base['F'] + 24; xa = extrap(base, need); ta = xa*tot(base,'py')/base['polys']
        pr(f"  referentie A/py (= siqs.py): {base['rel']/tot(base,'py'):.1f} rel/s; tot {need} relaties {xa:.0f} polynomen = {ta:.1f} s")
        for (mode, var), st in R.items():
            if (mode, var) == ('A','py'): continue
            x = extrap(st, need); t = x*tot(st,var)/st['polys']
            pr(f"  {mode}/{var:<7}: {st['rel']/tot(st,var):6.1f} rel/s; tot {need} relaties {x:6.0f} polynomen = {t:5.1f} s -> zeeffase factor {ta/t:.2f} t.o.v. siqs.py; "
               f"per polynoom: zeef {1e3*st['t_sieve']/st['polys']:.3f} ms, verwerking {1e3*(tot(st,var)-st['t_sieve'])/st['polys']:.3f} ms")
        bestkey = min(R, key=lambda kv: extrap(R[kv], need)*tot(R[kv], kv[1])/R[kv]['polys'])
        st = R[bestkey]; f = ta/(extrap(st, need)*tot(st, bestkey[1])/st['polys'])
        pr(f"\nBeste variant: {bestkey[0]}/{bestkey[1]} met zeeffase-factor {f:.2f}. Voorspelling: 84 cijfers zeef 1310 s -> {1310/f:.0f} s; RSA-100 zeef ~11,5 u -> {11.5/f:.1f} u, plus algebra 13 min (dicht) / ~4 min (gestructureerd, 22.3).")
        pr("Kanttekening: een getal, 3000 polynomen per modus, 1 kern naast de nice-run (timing +-20 %); de zeef zelf (sieve_block) is in geen variant versneld; DLP-cykels groeien kwadratisch, dus bij een volledige run is C/rs relatief beter dan hier gemeten.")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r23_03.txt', 'w').write('\n'.join(out) + '\n')
