"""Ronde 22, idee 4: C-scan voor kandidaten (code/libr22scan.so) tegen de Python-verwerking van siqs.py, op 60 cijfers, modi A (LP = 100 pmax),
B (enkelvoudig tot pmax^2) en C (cofactor < LP^2, twee grote priemen). De worker van siqs.py is hier gekopieerd met een inwisselbare
kandidaatverwerking; zeef/scan zelf (libsiqs.so) is identiek. Relaties = vol + cykels (union-find) zoals in ronde 21.5."""
import sys, os, time, math, random, ctypes
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import siqs as S
from r14_common import miller_rabin, priemen
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIB = S.LIB
SC = ctypes.CDLL(os.path.abspath('code/libr22scan.so'))
U32P = ctypes.POINTER(ctypes.c_uint32); I32P = ctypes.POINTER(ctypes.c_int32)
SC.process.argtypes = [U32P, ctypes.c_int, I32P, I32P, ctypes.c_int, I32P, ctypes.POINTER(ctypes.c_int), ctypes.c_uint64, ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64)]
SC.process.restype = ctypes.c_int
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
def run(N, digits, mode, variant, P, sd=7, thr_bound=None, bench=None):
    """draait P polynomen; geeft statistiek. variant 'py' = verwerking als siqs.py (+ Python-rho voor DLP), 'c' = libr22scan."""
    F, M, s = S.params(digits)
    smallp = priemen(5000); k = S.knuth_schroeppel(N, smallp); kN = k*N
    fb, tsq = S.factor_base(kN, F); F = len(fb); pmax = fb[-1]
    LP = min(pmax*pmax, pmax*100)
    lp1, lp2 = {'A': (LP, LP), 'B': (pmax*pmax, pmax*pmax), 'C': (LP, LP*LP), 'C2': (LP, LP*LP)}[mode]
    if mode == 'C2': thr_bound = LP*pmax   # strengere zeefdrempel (LP^1,5) bij dezelfde DLP-acceptatie
    if thr_bound is None: thr_bound = lp2
    rnd = random.Random(sd*1000)
    primes_c = (ctypes.c_int32 * F)(*fb); logs = (ctypes.c_uint8 * F)()
    thr_log2 = math.log2(M) + 0.5*math.log2(kN) - math.log2(thr_bound) - 1.5   # zoals siqs.py met lp_bound = drempelgrens
    scale = min(1.0, 118.0/thr_log2)
    for i, p in enumerate(fb): logs[i] = max(1, int(round(math.log2(p)*scale)))
    thr = int(round(thr_log2*scale)); init = 128 - thr
    r1 = (ctypes.c_int32 * F)(); r2 = (ctypes.c_int32 * F)(); L = 2*M; Sv = (ctypes.c_uint8 * L)()
    MAXC = 4096; cand = (ctypes.c_int32 * MAXC)(); MAXH = 64; hit = (ctypes.c_int32 * MAXH)()
    idxbuf = (ctypes.c_int32 * 128)(); expbuf = (ctypes.c_int32 * 256)(); nexp = ctypes.c_int(); cof = (ctypes.c_uint64 * 3)(); limbs = (ctypes.c_uint32 * 16)()
    A_target = math.isqrt(2*kN) // M; qsize = A_target ** (1.0/s)
    while qsize > pmax/2 and s < 20: s += 1; qsize = A_target ** (1.0/s)
    fac = 2.0
    while True:
        pool = [i for i in range(6, F) if qsize/fac < fb[i] < qsize*fac and tsq[i] != 0]
        if len(pool) >= s + 6 or fac > 64: break
        fac *= 1.5
    if len(pool) < s + 6: pool = list(range(6, min(F, 6 + 4*s + 6)))
    seen_a = set(); npoly = 0
    stat = dict(cand=0, full=0, single=0, dlp=0, useless=0, t_sieve=0.0, t_proc=0.0)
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
        npol = 1 << (s-1)
        for ip in range(npol):
            if ip > 0:
                v = (ip & -ip).bit_length() - 1; sign = 1 if (ip >> (v+1)) & 1 else -1
                b = b + 2*sign*B[v]; LIB.update_roots(r1, r2, d_arrays[v], primes_c, F, sign)
            t1 = time.time()
            LIB.sieve_block(Sv, L, primes_c, logs, r1, r2, F, 1, M, init)
            nc = LIB.scan_block(Sv, L, cand, MAXC)
            t2 = time.time(); stat['t_sieve'] += t2 - t1
            for ci in range(nc):
                j = cand[ci]; x = j - M; axb = a*x + b; Qa = axb*axb - kN; Q = Qa // a
                if Q == 0: continue
                stat['cand'] += 1
                if Q < 0: Q = -Q
                X = axb % N
                if bench is not None and bench['n'] < 3000:
                    tb = time.time(); _Q = ((a*x+b)**2 - kN)//a; tb1 = time.time(); _nh = LIB.hits(j, primes_c, r1, r2, F, M, hit, MAXH); tb2 = time.time()
                    _b = Q.to_bytes(64, 'little'); ctypes.memmove(limbs, _b, 4*((Q.bit_length()+31)//32)); tb3 = time.time()
                    bench['Q'] += tb1-tb; bench['hits'] += tb2-tb1; bench['bytes'] += tb3-tb2; bench['n'] += 1
                if variant == 'py':
                    while Q % 2 == 0: Q //= 2
                    nh = LIB.hits(j, primes_c, r1, r2, F, M, hit, MAXH)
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
                    nh = LIB.hits(j, primes_c, r1, r2, F, M, hit, MAXH)
                    n_idx = 0
                    idxbuf[n_idx] = 0; n_idx += 1   # priem 2 (index 0)
                    for hi_ in range(nh): idxbuf[n_idx] = hit[hi_]; n_idx += 1
                    for i in qi: idxbuf[n_idx] = i; n_idx += 1
                    bts = Q.to_bytes(64, 'little'); nl = (Q.bit_length() + 31) // 32
                    ctypes.memmove(limbs, bts, 4*nl)
                    SC.process(limbs, nl, primes_c, idxbuf, n_idx, expbuf, ctypes.byref(nexp), lp1, lp2, cof)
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
    stat.update(F=F, M=M, pmax=pmax, LP=LP, lp1=lp1, lp2=lp2, polys=npoly, cyc=cyc, rel=stat['full'] + cyc, curve=curve)
    return stat
if __name__ == '__main__':
    digits = 60
    N, p, qv = S.random_semiprime(digits, random.Random(7 + digits))
    pr(f"# Ronde 22 idee 4: C-scan voor kandidaten tegen Python-verwerking; {digits} cijfers, N = {N}; worker in-proces (1 kern), zelfde zaad per modus; naast de nice-10 RSA-100-run")
    pr("# modus A: LP = 100 pmax; B: enkelvoudig tot pmax^2; C: cofactor < LP^2 (twee grote priemen). 'py' = verwerking als siqs.py + Python-rho-split; 'c' = korte deling + Miller-Rabin + 64-bit rho in C")
    P = 3000; R = {}
    BENCH = dict(n=0, Q=0.0, hits=0.0, bytes=0.0)
    for mode, var in (('A','py'), ('A','c'), ('B','py'), ('C','py'), ('C','c'), ('C2','c'), ('C2','py')):
        if True:
            if time.time() - t0 > 50: pr(f"  {mode}/{var} overgeslagen (tijdbudget)"); continue
            st = run(N, digits, mode, var, P, bench=(BENCH if (mode, var) == ('C', 'c') else None)); R[(mode, var)] = st
            tt = st['t_sieve'] + st['t_proc']
            pr(f"\n=== modus {mode} / {var}: F={st['F']} pmax={st['pmax']} lp1={st['lp1']} lp2={st['lp2']}; {st['polys']} polynomen; zeef+scan {st['t_sieve']:.2f} s, verwerking {st['t_proc']:.2f} s ({1e6*st['t_proc']/max(1,st['cand']):.1f} us/kandidaat), totaal {tt:.2f} s")
            pr(f"  kandidaten {st['cand']} ({st['cand']/st['polys']:.2f}/polynoom): vol {st['full']}, enkel {st['single']}, dubbel {st['dlp']}, onbruikbaar {st['useless']}; relaties = vol + cykels = {st['full']} + {st['cyc']} = {st['rel']} -> {st['rel']/tt:.1f} rel/s")
    if BENCH['n']:
        n = BENCH['n']; pr(f"\nKosten per kandidaat (modus C, {n} kandidaten): Q als bignum {1e6*BENCH['Q']/n:.1f} us, hits() in C over F = 3000 priemen {1e6*BENCH['hits']/n:.1f} us, to_bytes+memmove {1e6*BENCH['bytes']/n:.1f} us; rest = Python-lus en ctypes-aanroep")
    pr("\nSamenvatting (relaties per seconde, 1 kern):")
    for mode in ('A', 'B', 'C', 'C2'):
        if (mode, 'py') in R and (mode, 'c') in R:
            a, c = R[(mode, 'py')], R[(mode, 'c')]
            ra = a['rel']/(a['t_sieve']+a['t_proc']); rc = c['rel']/(c['t_sieve']+c['t_proc'])
            pr(f"  modus {mode}: py {ra:.1f} rel/s, c {rc:.1f} rel/s -> C-scan factor {rc/ra:.2f}; verwerking per kandidaat {1e6*a['t_proc']/max(1,a['cand']):.1f} -> {1e6*c['t_proc']/max(1,c['cand']):.1f} us")
    for cm in ('C', 'C2'):
      if ('A', 'py') in R and (cm, 'c') in R:
        a, c = R[('A', 'py')], R[(cm, 'c')]
        need = a['F'] + 24
        def extrap(st):
            n = st['polys']; al = st['full']/n; be = st['cyc']/n**2
            return (-al + math.sqrt(al*al + 4*be*need))/(2*be) if be > 0 else need/al
        xa, xc = extrap(a), extrap(c)
        ta = xa * (a['t_sieve']+a['t_proc'])/a['polys']; tc = xc * (c['t_sieve']+c['t_proc'])/c['polys']
        pr(f"\nTot {need} relaties (vol lineair, cykels kwadratisch in polynomen): A/py tegen {cm}/c: {xa:.0f} polynomen = {ta:.1f} s; C/c {xc:.0f} polynomen = {tc:.1f} s -> zeeffase factor {ta/tc:.2f} sneller")
        pr(f"Voorspelling (zeeftijd schaalt mee, algebra uit ronde 21.4 / 22.3): 84 cijfers zeef 1310 s -> {1310/(ta/tc):.0f} s; RSA-100 zeef ~11,5 u -> {11.5/(ta/tc):.1f} u, plus algebra 13 min (dicht) of ~4 min (gestructureerd, idee 3).")
        pr("Kanttekening: een getal, 3000 polynomen per modus, 1 kern naast een nice-run; DLP-cykels groeien kwadratisch, dus de C-winst in modus C is bij de volledige run groter dan hier gemeten.")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r22_04.txt', 'w').write('\n'.join(out) + '\n')
