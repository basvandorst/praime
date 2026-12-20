#!/usr/bin/env python3
"""SIQS v2 (ronde 24.6): kopie van siqs.py met (a) gestructureerde Gauss (22.3), (b) blok-Lanczos (23.4), (c) C-resieve/scan modus B (23.3).
Origineel siqs.py blijft onaangeroerd (RSA-100-run). Keuze via siqs(N, solver='dense'|'struct'|'lanczos', scan='py'|'cB').
Gebruik: python3 siqs.py N  |  python3 siqs.py --digits D [--seed S]  |  python3 siqs.py --schaal 30,36,42,...
"""
import sys, os, math, time, random, ctypes, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r14_common import miller_rabin, priemen as zeef

LIB = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libsiqs.so'))
I32P = ctypes.POINTER(ctypes.c_int32); U8P = ctypes.POINTER(ctypes.c_uint8)
LIB.sieve_block.argtypes = [U8P, ctypes.c_int, I32P, U8P, I32P, I32P, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint8]
LIB.scan_block.argtypes = [U8P, ctypes.c_int, I32P, ctypes.c_int]; LIB.scan_block.restype = ctypes.c_int
LIB.hits.argtypes = [ctypes.c_int, I32P, I32P, I32P, ctypes.c_int, ctypes.c_int, I32P, ctypes.c_int]; LIB.hits.restype = ctypes.c_int
LIB.update_roots.argtypes = [I32P, I32P, I32P, I32P, ctypes.c_int, ctypes.c_int]

# ---------- rekenhulpen ----------
def legendre(a, p):
    return pow(a % p, (p - 1) // 2, p)

def sqrt_mod(n, p):
    """Tonelli–Shanks, p oneven priem, n QR (of 0)."""
    n %= p
    if n == 0: return 0
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while legendre(z, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

def knuth_schroeppel(N, primes, kmax=71):
    best, bestk = -1e9, 1
    for k in range(1, kmax + 1):
        if any(k % (q * q) == 0 for q in (2, 3, 5, 7)): continue
        kN = k * N
        f = -0.5 * math.log(k)
        m8 = kN % 8
        f += {1: 2 * math.log(2), 5: math.log(2), 3: 0.5 * math.log(2), 7: 0.5 * math.log(2)}.get(m8, 0)
        for p in primes[1:200]:
            if k % p == 0: f += math.log(p) / (p - 1)
            elif legendre(kN, p) == 1: f += 2 * math.log(p) / (p - 1)
        if f > best: best, bestk = f, k
    return bestk

def params(digits):
    """(factorbasisgrootte F, halve zeefbreedte M, aantal priemen s in a, grote-priemfactor LPmult, slack-bits)"""
    tabel = [(20, 60, 12000, 2), (26, 110, 16000, 3), (30, 180, 20000, 3), (36, 350, 30000, 4), (42, 650, 40000, 5),
             (48, 1100, 55000, 6), (54, 1900, 65536, 7), (60, 3000, 98304, 8), (66, 4600, 131072, 9),
             (72, 6800, 196608, 10), (78, 9500, 262144, 11), (84, 13000, 327680, 12), (90, 18000, 393216, 13),
             (100, 30000, 524288, 14)]
    for d, F, M, s in tabel:
        if digits <= d: return F, M, s
    return tabel[-1][1:]

# ---------- factorbasis ----------
def factor_base(kN, F):
    primes = zeef(max(2000, int(F * 40 * math.log(F + 10))))
    fb = [2]; t = [kN % 2]
    for p in primes[1:]:
        if len(fb) >= F: break
        l = legendre(kN, p)
        if l == 1 or l == 0:
            fb.append(p); t.append(sqrt_mod(kN, p))
    return fb, t

# ---------- werker ----------
RS = None
RS2 = None
def load_rs2():
    global RS2
    RS2 = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libr28rel.so'))
    I16P = ctypes.POINTER(ctypes.c_int16); U32P = ctypes.POINTER(ctypes.c_uint32); U64P = ctypes.POINTER(ctypes.c_uint64)
    RS2.resieve.argtypes = [I32P, ctypes.c_int, I16P, ctypes.c_int, I32P, I32P, I32P, ctypes.c_int, ctypes.c_int, ctypes.c_int, I32P, I32P, ctypes.c_int]
    RS2.process_all.argtypes = [I32P, ctypes.c_int, ctypes.c_int, U32P, U32P, U32P, I32P, I32P, ctypes.c_int, I32P, I32P, ctypes.c_int, I32P, ctypes.c_int,
                                ctypes.c_uint64, ctypes.c_uint64, I32P, U64P, U64P, I32P, I32P, ctypes.c_int]
    RS2.process_all.restype = ctypes.c_int
    RS2.pack_rels.argtypes = [I32P, ctypes.c_int, ctypes.c_int, U32P, U32P, I32P, U64P, I32P, I32P, ctypes.c_int, I32P, ctypes.c_int,
                              U32P, I32P, I32P, U64P, ctypes.c_int, ctypes.c_int]
    RS2.pack_rels.restype = ctypes.c_int
def pairs_to_exps(b):
    """bytes van int32-paren (kolom, exponent) -> dict (ronde 28.2)"""
    import array
    a = array.array('i'); a.frombytes(b); d = {}
    for i in range(0, len(a), 2): d[a[i]] = d.get(a[i], 0) + a[i+1]
    return d
def load_rs():
    global RS
    RS = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libr23resieve.so'))
    I16P = ctypes.POINTER(ctypes.c_int16); U32P = ctypes.POINTER(ctypes.c_uint32); U64P = ctypes.POINTER(ctypes.c_uint64)
    RS.resieve.argtypes = [I32P, ctypes.c_int, I16P, ctypes.c_int, I32P, I32P, I32P, ctypes.c_int, ctypes.c_int, ctypes.c_int, I32P, I32P, ctypes.c_int]
    RS.process_all.argtypes = [I32P, ctypes.c_int, ctypes.c_int, U32P, U32P, U32P, I32P, I32P, ctypes.c_int, I32P, I32P, ctypes.c_int, I32P, ctypes.c_int,
                               ctypes.c_uint64, ctypes.c_uint64, I32P, U64P, U64P, I32P, I32P, ctypes.c_int]
    RS.process_all.restype = ctypes.c_int
NL = 20
def limbs(v, arr):
    ctypes.memmove(arr, v.to_bytes(4*NL, 'little', signed=True), 4*NL)

# Ronde 26.2: kleine-priem-variatie (priemen < skip_p niet zeven, drempel verlaagd met skip_frac x verwachte logsom; Pomerance/Silverman)
# en resieve-ondergrens rs_p (priemen eronder per kandidaat via proefdeling in C). Standaard = gedrag van ronde 24.6.
V2CFG = dict(skip_p=int(os.environ.get('V2_SKIP_P', '2')), skip_frac=float(os.environ.get('V2_SKIP_FRAC', '0')), rs_p=int(os.environ.get('V2_RS_P', '1024')))
def worker(wid, N, kN, k, fb, tsq, M, s, lp_bound, slack, seed, q_out, stop_evt, scan='py'):
    rnd = random.Random(seed)
    PACK = scan == 'cC'
    if PACK:
        scan = 'cB'; load_rs2(); RSX = RS2
        MAXREL = 4096; MAXPAIRS = 4096 * 2 * 80
        X_out = (ctypes.c_uint32 * (MAXREL * NL))(); pairs_out = (ctypes.c_int32 * MAXPAIRS)(); off_out = (ctypes.c_int32 * (MAXREL + 1))(); lp_out = (ctypes.c_uint64 * MAXREL)()
        X_mv = memoryview(X_out).cast('B'); pairs_mv = memoryview(pairs_out).cast('B')
    if scan == 'cB':
        if not PACK: load_rs(); RSX = RS
        FIRST = sum(1 for p in fb if p < V2CFG['rs_p']); MAXPER = 48; MAXE = 64
        mark = (ctypes.c_int16 * (2 * M))(); ctypes.memset(mark, 0xff, 4 * M)
        lists = (ctypes.c_int32 * (4096 * MAXPER))(); counts = (ctypes.c_int32 * 4096)()
        a_l = (ctypes.c_uint32 * NL)(); b2_l = (ctypes.c_uint32 * NL)(); c_l = (ctypes.c_uint32 * NL)()
        typ_a = (ctypes.c_int32 * 4096)(); f1_a = (ctypes.c_uint64 * 4096)(); f2_a = (ctypes.c_uint64 * 4096)()
        exps_a = (ctypes.c_int32 * (4096 * 2 * MAXE))(); nexp_a = (ctypes.c_int32 * 4096)(); qi_a = (ctypes.c_int32 * 32)()
    F = len(fb); fb_idx = {p: i for i, p in enumerate(fb)}
    pmax = fb[-1]
    primes_c = (ctypes.c_int32 * F)(*fb)
    logs = (ctypes.c_uint8 * F)()
    # schaal zodat drempel <= 120 past in de 128-truc
    thr_log2 = math.log2(M) + 0.5 * math.log2(kN) - math.log2(lp_bound) - slack
    scale = min(1.0, 118.0 / thr_log2)
    for i, p in enumerate(fb): logs[i] = max(1, int(round(math.log2(p) * scale)))
    thr = int(round(thr_log2 * scale)); init = 128 - thr
    SKIPIDX = 1; INIT2 = init
    if scan == 'cB' and V2CFG['skip_p'] > 2:
        SKIPIDX = sum(1 for p in fb if p < V2CFG['skip_p'])
        INIT2 = min(255, max(0, int(round(init + V2CFG['skip_frac'] * sum(2 * logs[i] / fb[i] for i in range(1, SKIPIDX))))))
    r1 = (ctypes.c_int32 * F)(); r2 = (ctypes.c_int32 * F)()
    L = 2 * M
    S = (ctypes.c_uint8 * L)()
    MAXC = 4096; cand = (ctypes.c_int32 * MAXC)()
    MAXH = 64; hit = (ctypes.c_int32 * MAXH)()
    # a-keuze: doel A = sqrt(2kN)/M, q's uit het midden van de factorbasis
    A_target = math.isqrt(2 * kN) // M
    qsize = A_target ** (1.0 / s)
    while qsize > pmax / 2 and s < 20:   # kleine getallen: meer, kleinere q's
        s += 1; qsize = A_target ** (1.0 / s)
    fac = 2.0
    while True:
        pool = [i for i in range(6, F) if qsize / fac < fb[i] < qsize * fac and tsq[i] != 0]
        if len(pool) >= s + 6 or fac > 64: break
        fac *= 1.5
    if len(pool) < s + 6: pool = list(range(6, min(F, 6 + 4 * s + 6)))
    seen_a = set()
    batch = []; npoly = 0; a_iter = 0
    while not stop_evt.is_set():
        # kies s-1 willekeurige q's, de laatste zo dat a dicht bij A_target ligt
        best = None
        for _ in range(50):
            qi = rnd.sample(pool, s - 1)
            a = 1
            for i in qi: a *= fb[i]
            rest = A_target // a if a else 0
            # zoek fb-priem dichtst bij rest, niet in qi, index > 5
            # laatste q: dichtst bij rest, niet in qi, niet p | k (tsq = 0: B_l zou 0 worden en b/-b dubbel geven), niet te klein
            j = min(range(6, F), key=lambda i: abs(fb[i] - rest) if (i not in qi and tsq[i] != 0 and fb[i] > 60) else 1 << 62)
            if tsq[j] == 0 or fb[j] <= 60: continue
            dev = abs(math.log(fb[j] * a / A_target))
            if best is None or dev < best[0]: best = (dev, list(qi) + [j], a * fb[j])
            if dev < 0.7:
                qi.append(j); a *= fb[j]; break
        else:
            if best is None: continue
            qi, a = best[1], best[2]   # beste benadering accepteren
        key = tuple(sorted(qi))
        if key in seen_a: continue
        seen_a.add(key); a_iter += 1
        # B_l
        B = []
        for i in qi:
            q = fb[i]; aq = a // q
            g = tsq[i] * pow(aq, -1, q) % q
            if g > q // 2: g = q - g
            B.append(aq * g)
        b = sum(B)
        # wortels en delta's
        ainv = [0] * F
        d_arrays = []
        for i in range(F):
            p = fb[i]
            if i in qi or p == 2 or a % p == 0:
                r1[i] = -1; r2[i] = -1
            else:
                ai = pow(a % p, -1, p); ainv[i] = ai
                bm = b % p
                r1[i] = (tsq[i] - bm) * ai % p
                r2[i] = (-tsq[i] - bm) * ai % p
        for Bl in B:
            arr = (ctypes.c_int32 * F)()
            for i in range(F):
                if r1[i] >= 0: arr[i] = (2 * Bl % fb[i]) * ainv[i] % fb[i]
            d_arrays.append(arr)
        qset = set(qi)
        if scan == 'cB':
            for h_, i in enumerate(qi): qi_a[h_] = i
            limbs(a, a_l)
        npol = 1 << (s - 1)
        for ip in range(npol):
            if ip > 0:
                # Gray-code: v = index van laagste gezette bit van ip; teken via bit v+1 van ip ... standaard SIQS
                v = (ip & -ip).bit_length() - 1
                sign = 1 if (ip >> (v + 1)) & 1 else -1   # b_new = b + 2*sign*B_v  (vgl. Contini)
                b = b + 2 * sign * B[v]
                LIB.update_roots(r1, r2, d_arrays[v], primes_c, F, sign)
            LIB.sieve_block(S, L, primes_c, logs, r1, r2, F, SKIPIDX, M, INIT2)
            nc = LIB.scan_block(S, L, cand, MAXC)
            if scan == 'cB':
                if nc: RSX.resieve(cand, nc, mark, L, primes_c, r1, r2, F, FIRST, M, lists, counts, MAXPER)
                limbs(2 * b, b2_l); limbs((b * b - kN) // a, c_l)
                nacc = RSX.process_all(cand, nc, M, a_l, b2_l, c_l, primes_c, r1, FIRST, lists, counts, MAXPER, qi_a, len(qi), lp_bound, lp_bound,
                               typ_a, f1_a, f2_a, exps_a, nexp_a, MAXE)
                if PACK:
                    if nacc:
                        nr = RSX.pack_rels(cand, nc, M, a_l, b2_l, typ_a, f1_a, exps_a, nexp_a, MAXE, qi_a, len(qi), X_out, pairs_out, off_out, lp_out, MAXREL, MAXPAIRS)
                        for r_ in range(nr):
                            batch.append((int.from_bytes(X_mv[r_*4*NL:(r_+1)*4*NL], 'little'), bytes(pairs_mv[4*off_out[r_]:4*off_out[r_+1]]), int(lp_out[r_])))
                    nc = 0
                for ci in range(nc):
                    typ = typ_a[ci]
                    if typ < 0: continue
                    x = cand[ci] - M; axb = a * x + b
                    exps = {}; base = ci * 2 * MAXE
                    for e in range(nexp_a[ci]):
                        idx, cnt = exps_a[base + 2 * e], exps_a[base + 2 * e + 1]
                        col = 0 if idx == -1 else idx + 1
                        exps[col] = exps.get(col, 0) + cnt
                    for i in qi: exps[i + 1] = exps.get(i + 1, 0) + 1
                    batch.append((axb % N, exps, 1 if typ == 0 else int(f1_a[ci])))
                nc = 0
            for ci in range(nc):
                j = cand[ci]; x = j - M
                axb = a * x + b
                Qa = axb * axb - kN
                assert Qa % a == 0
                Q = Qa // a
                if Q == 0: continue
                exps = {}
                if Q < 0: Q = -Q; exps[0] = 1
                while Q % 2 == 0: Q //= 2; exps[1] = exps.get(1, 0) + 1
                nh = LIB.hits(j, primes_c, r1, r2, F, M, hit, MAXH)
                for hi_ in range(nh):
                    i = hit[hi_]; p = fb[i]
                    while Q % p == 0: Q //= p; exps[i + 1] = exps.get(i + 1, 0) + 1
                for i in qi:
                    p = fb[i]
                    while Q % p == 0: Q //= p; exps[i + 1] = exps.get(i + 1, 0) + 1
                # a zelf in de relatie: (ax+b)^2 ≡ a*Q (mod N)
                for i in qi: exps[i + 1] = exps.get(i + 1, 0) + 1
                dbg = (a, b, x, a_iter, ip, tuple(qi)) if DEBUG else ()
                if Q == 1:
                    batch.append((axb % N, exps, 1) + dbg)
                elif Q < lp_bound:
                    batch.append((axb % N, exps, Q) + dbg)
            npoly += 1
            if len(batch) >= 16 or (npoly % 32 == 0 and batch):
                q_out.put((wid, batch, npoly)); batch = []
            if stop_evt.is_set(): break
    if batch: q_out.put((wid, batch, npoly))

# ---------- lineaire algebra en wortel ----------
def solve(rels, F, N):
    """rels: lijst (X, exps, extra) met exps dict kolom->exponent; extra = product van grote priemen (kwadraat erin).
    Geeft factor of None."""
    pivots = {}; deps = []
    for ri, (X, exps, extra) in enumerate(rels):
        row = 0
        for c, e in exps.items():
            if e & 1: row |= 1 << c
        hist = 1 << ri
        while row:
            lb = row & -row
            if lb in pivots:
                prow, phist = pivots[lb]; row ^= prow; hist ^= phist
            else:
                pivots[lb] = (row, hist); break
        if row == 0: deps.append(hist)
    for hist in deps:
        X = 1; tot = {}; extra = 1
        i = 0; h = hist
        while h:
            if h & 1:
                x, exps, ex = rels[i]
                X = X * x % N; extra = extra * ex % N
                for c, e in exps.items(): tot[c] = tot.get(c, 0) + e
            h >>= 1; i += 1
        Y = extra
        for c, e in tot.items():
            assert e % 2 == 0
            if c == 0: continue  # teken: (-1)^(e/2) hoeft niet (kwadraat)
            # kolom c -> priem
            Y = Y * pow(FBG[c - 1], e // 2, N) % N
        if (X * X - Y * Y) % N != 0:
            STATS['fout'] += 1; continue
        for g in (math.gcd(X - Y, N), math.gcd(X + Y, N)):
            if 1 < g < N: return g
        STATS['triviaal'] += 1
    STATS['deps'] = len(deps)
    return None

def rows_of(rels):
    R = []
    for ri, (X, exps, extra) in enumerate(rels):
        row = 0
        for c, e in exps.items():
            if e & 1: row |= 1 << c
        R.append([row, 1 << ri])
    return R
def dense_deps(R):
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
def structured(R, maxw=12, fill=1.5, excess=24):
    """Gestructureerde Gauss (22.3): singletons weg, lichte kolommen elimineren met lichtste rij als pivot. R: lijst [row, hist]."""
    rows = {i: r for i, r in enumerate(R)}; cols = {}
    for i, (row, h) in rows.items():
        b = row
        while b:
            lb = b & -b; cols.setdefault(lb, set()).add(i); b ^= lb
    w0 = sum(bin(r[0]).count('1') for r in rows.values()) / max(1, len(rows))
    def remove_row(i):
        row, h = rows.pop(i); b = row
        while b:
            lb = b & -b; s_ = cols.get(lb)
            if s_ is not None:
                s_.discard(i)
                if not s_: del cols[lb]
            b ^= lb
    changed = True
    while changed:
        changed = False
        for lb in [c for c, s_ in cols.items() if len(s_) == 1]:
            if lb in cols and len(cols[lb]) == 1:
                remove_row(next(iter(cols[lb]))); changed = True
    wlim = fill * w0; nelim = 0
    while True:
        if len(rows) - len(cols) < excess: break
        light = sorted((len(s_), c) for c, s_ in cols.items() if len(s_) <= maxw)
        if not light: break
        done_any = False
        for wcol, lb in light:
            if lb not in cols or len(cols[lb]) > maxw: continue
            if len(rows) - len(cols) < excess: break
            s_ = cols[lb]; piv = min(s_, key=lambda i: bin(rows[i][0]).count('1'))
            prow, phist = rows[piv]
            for i in [i for i in s_ if i != piv]:
                row, h = rows[i]; b = prow
                while b:
                    cb = b & -b
                    if row & cb: cols[cb].discard(i)
                    else: cols.setdefault(cb, set()).add(i)
                    b ^= cb
                rows[i] = [row ^ prow, h ^ phist]
            remove_row(piv)
            if lb in cols: del cols[lb]
            nelim += 1; done_any = True
            if nelim % 50 == 0 and sum(bin(r[0]).count('1') for r in rows.values()) / max(1, len(rows)) > wlim: break
        if not done_any or sum(bin(r[0]).count('1') for r in rows.values()) / max(1, len(rows)) > wlim: break
    if len(rows) > len(cols) + excess:
        keep = sorted(rows, key=lambda i: bin(rows[i][0]).count('1'))[:len(cols) + excess]
        rows = {i: rows[i] for i in keep}
    return list(rows.values()), dict(n0=len(R), n=len(rows), c=len(cols))
def solve_any(rels, F, N, solver='dense'):
    """Geeft (factor, info). dense = originele solve(); struct = gestructureerd + dicht; lanczos = blok-Lanczos N=64."""
    if rels and type(rels[0][1]) is bytes:   # ronde 28.2: relaties als bytes-paren -> pas hier naar dict
        rels[:] = [(X, pairs_to_exps(e), ex) for X, e, ex in rels]
    if solver == 'dense': return solve(rels, F, N), {}
    fb = FBG
    if solver == 'struct':
        R2, st = structured(rows_of(rels)); deps = dense_deps(R2)
    elif solver == 'c':
        R2, st = structured(rows_of(rels))
        D = c_dense_deps([r[0] for r in R2], F + 1)
        deps = []
        for dmask in D:
            h = 0; i = 0
            while dmask:
                if dmask & 1: h ^= R2[i][1]
                dmask >>= 1; i += 1
            deps.append(h)
    else:
        from r24_lanczos_lib import Lanczos
        rowcols = [[c for c, e in exps.items() if e & 1] for X, exps, extra in rels]
        Lz = Lanczos(rowcols, F + 1, N=64, seed=1); deps = Lz.run(); st = dict(iters=Lz.iters)
    st['deps'] = len(deps)
    for h in deps:
        g = factor_from_hist(rels, h, N, fb)
        if g not in (None, 'FOUT'): return g, st
    return None, st
# ---------- ronde 29.2: dichte GF(2)-eliminatie in C (M4RI, code/r28_03_gf2_c.c -> libr28gf2.so) na gestructureerde voorreductie ----------
_GF2 = None
def c_dense_deps(rowints, ncols, maxdeps=64):
    """rowints: Python-ints (bit c = kolom c). Geeft lijst van afhankelijkheden als Python-ints over rij-indices."""
    global _GF2
    import ctypes
    if _GF2 is None:
        _GF2 = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libr28gf2.so'))
        U64P = ctypes.POINTER(ctypes.c_uint64)
        _GF2.gf2_deps.argtypes = [U64P, ctypes.c_int, ctypes.c_int, ctypes.c_int, U64P, ctypes.c_int, ctypes.c_int, U64P, ctypes.c_int, ctypes.POINTER(ctypes.c_int)]
        _GF2.gf2_deps.restype = ctypes.c_int
    n = len(rowints); nw = (ncols + 63)//64; nh = (n + 63)//64
    rows = (ctypes.c_uint64 * (n*nw))(); hist = (ctypes.c_uint64 * (n*nh))(); deps = (ctypes.c_uint64 * (maxdeps*nh))()
    mv = memoryview(rows).cast('B')
    for i, r in enumerate(rowints): mv[i*nw*8:(i+1)*nw*8] = r.to_bytes(nw*8, 'little')
    rank = ctypes.c_int(0)
    nd = _GF2.gf2_deps(rows, n, ncols, nw, hist, nh, 1, deps, maxdeps, ctypes.byref(rank))
    dv = memoryview(deps).cast('B')
    return [int.from_bytes(dv[k*nh*8:(k+1)*nh*8], 'little') for k in range(nd)]

FBG = None
DEBUG = bool(os.environ.get('SIQS_DEBUG'))
STATS = {'fout': 0, 'triviaal': 0, 'deps': 0}
CHECK = True

def siqs(N, verbose=True, nproc=2, seed=1, solver='dense', scan='py', keep_rels=None):
    global FBG
    t0 = time.time()
    digits = len(str(N))
    F, M, s = params(digits)
    smallp = zeef(5000)
    k = int(os.environ['SIQS_K']) if os.environ.get('SIQS_K') else knuth_schroeppel(N, smallp)
    kN = k * N
    fb, tsq = factor_base(kN, F)
    FBG = fb
    F = len(fb); pmax = fb[-1]
    lp_bound = pmax * pmax if scan in ('cB', 'cC') else min(pmax * pmax, pmax * 100)
    slack = 1.5
    if verbose:
        print(f"N={N} ({digits} cijfers) k={k} F={F} pmax={pmax} M={M} s={s} LP<{lp_bound} scan={scan} solver={solver}", flush=True)
    q = mp.Queue(); stop = mp.Event()
    procs = [mp.Process(target=worker, args=(w, N, kN, k, fb, tsq, M, s, lp_bound, slack, seed * 1000 + w, q, stop, scan)) for w in range(nproc)]
    for p in procs: p.start()
    fulls = {}; partials = {}; combined = []; npoly = {}; nbad = [0]; seenX = set()
    need = F + 24; last = 0; t_sieve = time.time()
    nfull_raw = 0; npart_raw = 0
    while True:
        wid, batch, np_ = q.get()
        npoly[wid] = np_
        for rel in batch:
            X, exps, Lp = rel[:3]
            if CHECK and type(exps) is not bytes:
                v = Lp
                for c, e in exps.items():
                    v = v * pow(-1 if c == 0 else fb[c - 1], e, N) % N
                if (X * X - v) % N != 0:
                    nbad[0] += 1; continue
            if X in seenX or (N - X) in seenX: continue
            seenX.add(X)
            if Lp == 1:
                if X not in fulls: fulls[X] = (X, exps, 1); nfull_raw += 1
            else:
                npart_raw += 1
                if Lp in partials:
                    X2, e2, _ = partials[Lp]
                    if X2 == X: continue
                    if type(exps) is bytes: ex = exps + e2
                    else:
                        ex = dict(exps)
                        for c, e in e2.items(): ex[c] = ex.get(c, 0) + e
                    combined.append((X * X2 % N, ex, Lp))
                else:
                    partials[Lp] = (X, exps, Lp)
        tot = len(fulls) + len(combined)
        if verbose and tot - last >= max(20, F // 20):
            last = tot
            print(f"  {time.time()-t0:7.1f}s  rel {tot}/{need}  (vol {len(fulls)}, gecombineerd {len(combined)}, partieel {len(partials)}, polynomen {sum(npoly.values())})", flush=True)
        if tot >= need: break
    stop.set()
    t_sieve = time.time() - t_sieve
    for p in procs: p.join(timeout=5)
    for p in procs:
        if p.is_alive(): p.terminate()
    rels = list(fulls.values()) + combined
    if keep_rels is not None: keep_rels.append((rels, fb))
    t_la = time.time()
    g, _st = solve_any(rels, F, N, solver)
    if g is None:
        import pickle
        with open(os.environ.get('SIQS_DUMP', '/tmp/claude-1000/-tmp/523ba6d6-26c9-4bae-bfa7-83d94cb7c347/scratchpad/siqs_fail.pkl'), 'wb') as fh:
            pickle.dump((N, fb, rels), fh)
    t_la = time.time() - t_la
    tt = time.time() - t0
    if verbose and nbad[0]: print(f"  LET OP: {nbad[0]} foute relaties verworpen", flush=True)
    info = dict(digits=digits, k=k, F=F, M=M, s=s, pmax=pmax, rels=len(rels), fulls=len(fulls), combined=len(combined),
                partials=npart_raw, polys=sum(npoly.values()), t_total=tt, t_sieve=t_sieve, t_la=t_la, factor=g)
    if verbose:
        if g is None: print(f"  GEEN factor: afhankelijkheden {STATS['deps']}, fout {STATS['fout']}, triviaal {STATS['triviaal']}", flush=True)
        print(f"  klaar: {tt:.1f} s (zeef {t_sieve:.1f}, lin.alg. {t_la:.1f}); relaties {len(rels)} uit {sum(npoly.values())} polynomen; factor {g}", flush=True)
    return g, info

def random_semiprime(digits, rnd):
    while True:
        d1 = digits // 2; d2 = digits - d1
        p = rnd.randrange(10 ** (d1 - 1), 10 ** d1) | 1
        while not miller_rabin(p, 20): p += 2
        qv = rnd.randrange(10 ** (d2 - 1), 10 ** d2) | 1
        while not miller_rabin(qv, 20): qv += 2
        N = p * qv
        if len(str(N)) == digits and p != qv: return N, p, qv

if __name__ == '__main__':
    args = sys.argv[1:]
    if args and args[0] == '--digits':
        d = int(args[1]); sd = int(args[3]) if len(args) > 3 else 7
        N, p, qv = random_semiprime(d, random.Random(sd))
        g, info = siqs(N, seed=sd)
        print("controle:", g in (p, qv), p, qv)
    elif args and args[0] == '--schaal':
        ds = [int(x) for x in args[1].split(',')]; sd = int(args[3]) if len(args) > 3 else 7
        for d in ds:
            N, p, qv = random_semiprime(d, random.Random(sd + d))
            g, info = siqs(N, seed=sd + d)
            ok = g in (p, qv)
            print(f"SCHAAL {d} {info['t_total']:.2f} {info['t_sieve']:.2f} {info['t_la']:.2f} {info['F']} {info['M']} {info['s']} {info['rels']} {info['polys']} {ok}", flush=True)
    else:
        N = int(args[0]); g, info = siqs(N)
        print(g, N // g if g else None)
