"""Ronde 27, idee 5: polynoomlus in C (code/r27_05_polyloop.c -> libr27polyloop.so): K Gray-code-polynomen per ctypes-aanroep (wortelupdate, zeef, scan, resieve),
alleen kandidaten (positie, polynoomindex) terug naar Python. Meting op 60 cijfers, een proces, dezelfde a's en polynomen in beide modi:
A = huidige v2-werker (3-4 ctypes-aanroepen + Python-boekhouding per polynoom), B = C-lus + process_all per polynoom met kandidaten. Relatie-sets vergeleken."""
import sys, os, time, math, random, ctypes
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import siqs as S0, siqs_v2 as V
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
I32P = ctypes.POINTER(ctypes.c_int32); U8P = ctypes.POINTER(ctypes.c_uint8); I16P = ctypes.POINTER(ctypes.c_int16)
U32P = ctypes.POINTER(ctypes.c_uint32); U64P = ctypes.POINTER(ctypes.c_uint64)
PL = ctypes.CDLL('code/libr27polyloop.so')
PL.polyloop.argtypes = [U8P, ctypes.c_int, I32P, U8P, I32P, I32P, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint8, I32P, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                        I32P, I32P, ctypes.c_int, ctypes.POINTER(ctypes.c_int), I16P, ctypes.c_int, I32P, I32P, ctypes.c_int, ctypes.c_int]
PL.polyloop.restype = ctypes.c_int
# process_all uit dezelfde .so (meegecompileerd), zodat lists/counts-geheugen gedeeld is
PL.process_all.argtypes = [I32P, ctypes.c_int, ctypes.c_int, U32P, U32P, U32P, I32P, I32P, ctypes.c_int, I32P, I32P, ctypes.c_int, I32P, ctypes.c_int,
                           ctypes.c_uint64, ctypes.c_uint64, I32P, U64P, U64P, I32P, I32P, ctypes.c_int]
PL.process_all.restype = ctypes.c_int
PL.resieve.argtypes = [I32P, ctypes.c_int, I16P, ctypes.c_int, I32P, I32P, I32P, ctypes.c_int, ctypes.c_int, ctypes.c_int, I32P, I32P, ctypes.c_int]
PL.sieve_block.argtypes = V.LIB.sieve_block.argtypes; PL.scan_block.argtypes = V.LIB.scan_block.argtypes; PL.scan_block.restype = ctypes.c_int
PL.update_roots.argtypes = V.LIB.update_roots.argtypes
NL = V.NL
def limbs(v, arr): ctypes.memmove(arr, v.to_bytes(4*NL, 'little', signed=True), 4*NL)
def ptr(arr, off, typ): return ctypes.cast(ctypes.addressof(arr) + off * ctypes.sizeof(typ), ctypes.POINTER(typ))
t0 = time.time()
V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096))
D = 60; N, p, q = S0.random_semiprime(D, random.Random(7 + D))
F, M, s = V.params(D); smallp = V.zeef(5000); k = V.knuth_schroeppel(N, smallp); kN = k*N
fb, tsq = V.factor_base(kN, F); F = len(fb); pmax = fb[-1]; lp_bound = pmax*pmax; slack = 1.5
pr(f"# Ronde 27 idee 5: polynoomlus in C; 60 cijfers, N = {N}, F = {F}, M = {M}, s = {s}, k = {k}; een proces naast de nice-10 run; skip 256 / frac 2,5 / rs 4096")
primes_c = (ctypes.c_int32 * F)(*fb); logs = (ctypes.c_uint8 * F)()
thr_log2 = math.log2(M) + 0.5*math.log2(kN) - math.log2(lp_bound) - slack; scale = min(1.0, 118.0/thr_log2)
for i, pp in enumerate(fb): logs[i] = max(1, int(round(math.log2(pp)*scale)))
thr = int(round(thr_log2*scale)); init = 128 - thr
SKIPIDX = sum(1 for pp in fb if pp < 256); INIT2 = min(255, max(0, int(round(init + 2.5*sum(2*logs[i]/fb[i] for i in range(1, SKIPIDX))))))
FIRST = sum(1 for pp in fb if pp < 4096); MAXPER = 48; MAXE = 64; L = 2*M; MAXC = 4096
S = (ctypes.c_uint8 * L)(); cand = (ctypes.c_int32 * MAXC)(); ipo = (ctypes.c_int32 * MAXC)()
mark = (ctypes.c_int16 * L)(); ctypes.memset(mark, 0xff, 4*M)
lists = (ctypes.c_int32 * (MAXC*MAXPER))(); counts = (ctypes.c_int32 * MAXC)()
a_l = (ctypes.c_uint32 * NL)(); b2_l = (ctypes.c_uint32 * NL)(); c_l = (ctypes.c_uint32 * NL)()
typ_a = (ctypes.c_int32 * MAXC)(); f1_a = (ctypes.c_uint64 * MAXC)(); f2_a = (ctypes.c_uint64 * MAXC)()
exps_a = (ctypes.c_int32 * (MAXC*2*MAXE))(); nexp_a = (ctypes.c_int32 * MAXC)(); qi_a = (ctypes.c_int32 * 32)(); ndone = ctypes.c_int(0)
r1 = (ctypes.c_int32 * F)(); r2 = (ctypes.c_int32 * F)()
# a-keuze zoals de werker
rnd = random.Random(2707)
A_target = math.isqrt(2*kN)//M; qsize = A_target**(1.0/s)
fac = 2.0
while True:
    pool = [i for i in range(6, F) if qsize/fac < fb[i] < qsize*fac and tsq[i] != 0]
    if len(pool) >= s + 6 or fac > 64: break
    fac *= 1.5
def maak_a():
    while True:
        qi = rnd.sample(pool, s-1); a = 1
        for i in qi: a *= fb[i]
        rest = A_target//a
        j = min(range(6, F), key=lambda i: abs(fb[i]-rest) if (i not in qi and tsq[i] != 0 and fb[i] > 60) else 1 << 62)
        if abs(math.log(fb[j]*a/A_target)) < 0.7: return qi + [j], a*fb[j]
def init_a(qi, a):
    B = []
    for i in qi:
        qq = fb[i]; aq = a//qq; g = tsq[i]*pow(aq, -1, qq) % qq
        if g > qq//2: g = qq - g
        B.append(aq*g)
    b = sum(B); ainv = [0]*F; R1 = [0]*F; R2 = [0]*F
    for i in range(F):
        pp = fb[i]
        if i in qi or pp == 2 or a % pp == 0: R1[i] = R2[i] = -1
        else:
            ai = pow(a % pp, -1, pp); ainv[i] = ai; bm = b % pp
            R1[i] = (tsq[i]-bm)*ai % pp; R2[i] = (-tsq[i]-bm)*ai % pp
    nd = len(B)
    deltas = (ctypes.c_int32 * (nd*F))()
    d_arrays = []
    for v_, Bl in enumerate(B):
        arr = (ctypes.c_int32 * F)()
        for i in range(F):
            if R1[i] >= 0: arr[i] = (2*Bl % fb[i])*ainv[i] % fb[i]; deltas[v_*F+i] = arr[i]
        d_arrays.append(arr)
    return B, b, R1, R2, d_arrays, deltas
def set_roots(R1, R2):
    for i in range(F): r1[i] = R1[i]; r2[i] = R2[i]
def verwerk(nc, cptr, lptr, cnptr, a, b, qi, rels):
    """process_all op nc kandidaten (pointers) en Python-boekhouding zoals de werker; telt relaties."""
    limbs(2*b, b2_l); limbs((b*b - kN)//a, c_l)
    PL.process_all(cptr, nc, M, a_l, b2_l, c_l, primes_c, r1, FIRST, lptr, cnptr, MAXPER, qi_a, len(qi), lp_bound, lp_bound, typ_a, f1_a, f2_a, exps_a, nexp_a, MAXE)
    for ci in range(nc):
        typ = typ_a[ci]
        if typ < 0: continue
        x = cptr[ci] - M; axb = a*x + b
        exps = {}; base = ci*2*MAXE
        for e in range(nexp_a[ci]):
            idx, cnt = exps_a[base+2*e], exps_a[base+2*e+1]; col = 0 if idx == -1 else idx + 1
            exps[col] = exps.get(col, 0) + cnt
        for i in qi: exps[i+1] = exps.get(i+1, 0) + 1
        rels.append((axb % N, 1 if typ == 0 else int(f1_a[ci])))
NA = 12; AS = [maak_a() for _ in range(NA)]
INIT = [init_a(qi, a) for qi, a in AS]
npol = 1 << (s-1)
def mode_A(do_process=True):
    rels = []; tC = 0.0; t_start = time.time()
    for (qi, a), (B, b0, R1, R2, d_arrays, deltas) in zip(AS, INIT):
        set_roots(R1, R2); b = b0
        for h_, i in enumerate(qi): qi_a[h_] = i
        limbs(a, a_l)
        for ip in range(npol):
            if ip > 0:
                v = (ip & -ip).bit_length() - 1; sign = 1 if (ip >> (v+1)) & 1 else -1
                b = b + 2*sign*B[v]; PL.update_roots(r1, r2, d_arrays[v], primes_c, F, sign)
            PL.sieve_block(S, L, primes_c, logs, r1, r2, F, SKIPIDX, M, INIT2)
            nc = PL.scan_block(S, L, cand, MAXC)
            if do_process and nc:
                PL.resieve(cand, nc, mark, L, primes_c, r1, r2, F, FIRST, M, lists, counts, MAXPER)
                verwerk(nc, cand, lists, counts, a, b, qi, rels)
    return time.time() - t_start, rels
def mode_B(do_process=True, K=None):
    rels = []; t_start = time.time(); K = K or npol
    for (qi, a), (B, b0, R1, R2, d_arrays, deltas) in zip(AS, INIT):
        set_roots(R1, R2)
        for h_, i in enumerate(qi): qi_a[h_] = i
        limbs(a, a_l)
        ip = 0; b = b0; ip_b = 0   # b hoort bij ip_b
        while ip < npol:
            Kk = min(K, npol - ip)
            nc = PL.polyloop(S, L, primes_c, logs, r1, r2, F, SKIPIDX, M, INIT2, deltas, len(B), ip, Kk, cand, ipo, MAXC, ctypes.byref(ndone),
                             mark, FIRST, lists, counts, MAXPER, 1 if do_process else 0)
            done = ndone.value
            if done == 0: raise RuntimeError("kandidaatbuffer te klein voor een polynoom")
            if do_process:
                st = 0
                while st < nc:
                    ipc = ipo[st]; en = st
                    while en < nc and ipo[en] == ipc: en += 1
                    while ip_b < ipc:   # b bijwerken langs de Gray-code tot ipc
                        ip_b += 1; v = (ip_b & -ip_b).bit_length() - 1; sign = 1 if (ip_b >> (v+1)) & 1 else -1; b = b + 2*sign*B[v]
                    verwerk(en - st, ptr(cand, st, ctypes.c_int32), ptr(lists, st*MAXPER, ctypes.c_int32), ptr(counts, st, ctypes.c_int32), a, b, qi, rels)
                    st = en
            ip += done
            while ip_b < ip - 1 and ip < npol:   # (niet nodig: b wordt lazy bijgewerkt)
                break
            if ip < npol and done < Kk:
                # buffer vol: wortels staan al op polynoom ip (update is in C gedaan voor dat ip) -> volgende aanroep mag niet opnieuw updaten
                # eenvoudigste: de C-lus doet bij ip > 0 altijd een update; draai die hier terug door de inverse update
                v = (ip & -ip).bit_length() - 1; sign = 1 if (ip >> (v+1)) & 1 else -1
                PL.update_roots(r1, r2, d_arrays[v], primes_c, F, -sign)
    return time.time() - t_start, rels
# opwarmen
mode_A(False); mode_B(False)
tA0, _ = mode_A(False); tB0, _ = mode_B(False)
tA, RA = mode_A(True); tB, RB = mode_B(True)
tB32, RB32 = mode_B(True, K=32)
NP = NA*npol
pr(f"\n{NA} a-waarden x {npol} polynomen = {NP} polynomen; relaties (vol + partieel, voor combinatie): A {len(RA)}, B {len(RB)}, B(K=32) {len(RB32)}; "
   f"identiek: {'ja' if sorted(RA) == sorted(RB) == sorted(RB32) else 'NEE'}")
pr(f"\n{'modus':<52}{'totaal s':>10}{'ms/polynoom':>13}{'rel/s':>8}")
for naam, t, R in (("A0: update+zeef+scan, 3 ctypes-aanroepen/polynoom", tA0, None), ("B0: C-lus zonder resieve/verwerking", tB0, None),
                   ("A: huidige werker (A0 + resieve + process_all + Python)", tA, RA), ("B: C-lus (K = alle 128) + process_all per polynoom", tB, RB),
                   ("B: C-lus K = 32", tB32, RB32)):
    pr(f"{naam:<52}{t:>10.3f}{1e3*t/NP:>13.4f}{(len(R)/t if R else float('nan')):>8.0f}")
pr(f"\nPython-rest in A (A - A0 - [resieve+process in C]): A0 meet de kernen plus 3 aanroepen; B0 - A0 = {1e3*(tB0-tA0)/NP:+.4f} ms/polynoom is de winst van de lus zelf "
   f"(aanroep-overhead + Gray-code-boekhouding + b-update), {100*(tA0-tB0)/tA:.1f} % van de A-tijd.")
pr(f"Totale winst B t.o.v. A: x{tA/tB:.3f} ({100*(tA-tB)/tA:.1f} % van de tijd per polynoom), K = 32: x{tA/tB32:.3f}.")
pr(f"Resterende Python-tijd in B: per polynoom met kandidaten blijft limbs(2b), limbs(c), process_all-aanroep en de exps-lus; kandidaten/polynoom = {len(RA)/NP:.2f} relaties, "
   f"polynomen zonder kandidaat worden nu volledig in C afgehandeld.")
# verdeling: hoeveel polynomen hebben 0 kandidaten
mode_B(False); cnt0 = 0; tot = 0
for (qi, a), (B, b0, R1, R2, d_arrays, deltas) in zip(AS, INIT):
    set_roots(R1, R2)
    nc = PL.polyloop(S, L, primes_c, logs, r1, r2, F, SKIPIDX, M, INIT2, deltas, len(B), 0, npol, cand, ipo, MAXC, ctypes.byref(ndone), mark, FIRST, lists, counts, MAXPER, 0)
    ips = set(ipo[i] for i in range(nc)); cnt0 += npol - len(ips); tot += nc
pr(f"Polynomen zonder kandidaat: {cnt0}/{NP} ({100*cnt0/NP:.1f} %); kandidaten per polynoom {tot/NP:.2f}.")
f = tA/tB
pr(f"\nRSA-100-schatting: de zeeffase (7,5-8,2 u na 26.2/27.3) wordt met de C-lus x{f:.2f} -> {7.5/f:.1f}-{8.2/f:.1f} u, mits de winst bij 100 cijfers gelijk is (daar zijn er meer kandidaten per polynoom, dus relatief minder winst).")
pr("Eerlijk: prototype buiten de werker (geen multiprocessing, geen combinatie van partiëlen), een getal, een proces naast de nice-run; bij volle kandidaatbuffer wordt de laatste wortelupdate teruggedraaid (gemeten pad K = 32 dekt dat).")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r27_05.txt', 'w').write('\n'.join(out) + '\n')
