"""Ronde 23, idee 4: blok-Lanczos (Montgomery 1995) over GF(2) in zuivere Python, blokbreedte N (64 of 256) met Python-ints als N-bits-woorden.
Matrix: relaties x factorbasis uit code/siqs.py (54 en 60 cijfers); gezocht: x met A^T x = 0 (som van relatierijen = 0). B = A A^T symmetrisch.
Vergelijking met de dichte eliminatie van siqs.solve() en de gestructureerde Gauss van 22.3; extrapolatie naar 100 cijfers."""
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
# ---------- blokrekenen: blok = lijst van n ints (N bits); NxN-matrix = lijst van N ints (rijen) ----------
class Lanczos:
    def __init__(s, rowcols, ncols, N=64, seed=1):
        s.rc = rowcols; s.n = len(rowcols); s.ncols = ncols; s.N = N; s.NB = N // 8
        s.mask_all = (1 << N) - 1; s.rng = random.Random(seed)
        s.I = [1 << j for j in range(N)]
        s.t_B = s.t_inner = s.t_mul = s.t_sel = 0.0
    def apply_B(s, V):
        t = time.time(); rc = s.rc
        u = [0] * s.ncols
        for i, v in enumerate(V):
            if v:
                for j in rc[i]: u[j] ^= v
        W = [0] * s.n
        for i, cols in enumerate(rc):
            w = 0
            for j in cols: w ^= u[j]
            W[i] = w
        s.t_B += time.time() - t
        return W
    def apply_T(s, V):
        """A^T V: blok over kolommen (voor de eindcontrole)"""
        u = [0] * s.ncols
        for i, v in enumerate(V):
            if v:
                for j in s.rc[i]: u[j] ^= v
        return u
    def inner(s, V, W):
        """T = V^T W (N x N) via byte-groepering: 8 n + 16k operaties i.p.v. 32 n."""
        t = time.time(); N = s.N; NB = s.NB
        acc = [[0] * 256 for _ in range(NB)]
        for v, w in zip(V, W):
            if v and w:
                for b in range(NB):
                    byte = (v >> (8 * b)) & 255
                    if byte: acc[b][byte] ^= w
        T = [0] * N
        for b in range(NB):
            ab = acc[b]
            for val in range(1, 256):
                x = ab[val]
                if x:
                    vv = val; base = 8 * b
                    while vv:
                        lb = vv & -vv; T[base + lb.bit_length() - 1] ^= x; vv ^= lb
        s.t_inner += time.time() - t
        return T
    def mulVN(s, V, D):
        """V D (n x N) via bytetabellen."""
        t = time.time(); NB = s.NB
        if not any(D): s.t_mul += time.time() - t; return [0] * s.n
        tab = []
        for b in range(NB):
            tb = [0] * 256
            for val in range(1, 256):
                lb = val & -val; tb[val] = tb[val ^ lb] ^ D[8 * b + lb.bit_length() - 1]
            tab.append(tb)
        R = [0] * s.n
        for i, v in enumerate(V):
            if v:
                r = 0
                for b in range(NB):
                    byte = (v >> (8 * b)) & 255
                    if byte: r ^= tab[b][byte]
                R[i] = r
        s.t_mul += time.time() - t
        return R
    def mulNN(s, A, B):
        C = [0] * s.N
        for j, a in enumerate(A):
            c = 0
            while a:
                lb = a & -a; c ^= B[lb.bit_length() - 1]; a ^= lb
            C[j] = c
        return C
    def select(s, T, Sprev):
        """Montgomery: kies S (bitmasker) met T_SS inverteerbaar, voorkeur voor indices buiten Sprev; Winv = S (T_SS)^-1 S^T."""
        t = time.time(); N = s.N
        cols = [i for i in range(N) if not (Sprev >> i) & 1] + [i for i in range(N) if (Sprev >> i) & 1]
        M = [[T[i], 1 << i] for i in range(N)]
        mask = 0
        for i in range(N):
            d = cols[i]; bit = 1 << d; piv = None
            for j in range(i, N):
                if M[j][0] & bit: piv = j; break
            if piv is not None:
                M[i], M[piv] = M[piv], M[i]
                for j in range(N):
                    if j != i and (M[j][0] & bit): M[j][0] ^= M[i][0]; M[j][1] ^= M[i][1]
                mask |= bit
            else:
                for j in range(i, N):
                    if M[j][1] & bit: piv = j; break
                if piv is None: raise RuntimeError("select: geen pivot in beide helften (T is niet van volle rang in de zin van Montgomery)")
                M[i], M[piv] = M[piv], M[i]
                for j in range(N):
                    if j != i and (M[j][1] & bit): M[j][0] ^= M[i][0]; M[j][1] ^= M[i][1]
                M[i][0] = M[i][1] = 0
        W = [0] * N
        for i in range(N):
            d = cols[i]
            if (mask >> d) & 1: W[d] = M[i][1] & mask
        # controle: (W T) beperkt tot S = identiteit op S
        WT = s.mulNN(W, T)
        for d in range(N):
            if (mask >> d) & 1:
                if (WT[d] & mask) != (1 << d): raise RuntimeError("select: W_inv T != I op S")
            elif W[d]: raise RuntimeError("select: W_inv heeft rij buiten S")
        s.t_sel += time.time() - t
        return mask, W
    def run(s, maxiter=None):
        n, N = s.n, s.N
        Y = [s.rng.getrandbits(N) for _ in range(n)]
        V0 = s.apply_B(Y); V = V0
        Vm1 = [0] * n; Vm2 = [0] * n
        Wm1 = [0] * N; Wm2 = [0] * N; Sm1 = s.mask_all; Tm1 = [0] * N; T2m1 = [0] * N
        X = [0] * n; it = 0
        if maxiter is None: maxiter = n // (N - 1) + 20
        while True:
            AV = s.apply_B(V)
            T = s.inner(V, AV)
            if not any(T): break
            it += 1
            if it > maxiter: raise RuntimeError("geen convergentie")
            T2 = s.inner(AV, AV)
            Smask, W = s.select(T, Sm1)
            TT = [(T2[j] & Smask) ^ T[j] for j in range(N)]
            D = [s.I[j] ^ x for j, x in enumerate(s.mulNN(W, TT))]
            E = s.mulNN(Wm1, [T[j] & Smask for j in range(N)])
            if any(Wm2):
                P = [s.I[j] ^ x for j, x in enumerate(s.mulNN(Tm1, Wm1))]
                Q = [(T2m1[j] & Sm1) ^ Tm1[j] for j in range(N)]
                F = [f & Smask for f in s.mulNN(s.mulNN(Wm2, P), Q)]
            else: F = [0] * N
            VtV0 = s.inner(V, V0)
            XW = s.mulVN(V, s.mulNN(W, VtV0))
            X = [x ^ y for x, y in zip(X, XW)]
            VD = s.mulVN(V, D); VE = s.mulVN(Vm1, E); VF = s.mulVN(Vm2, F)
            Vnew = [(av & Smask) ^ vd ^ ve ^ vf for av, vd, ve, vf in zip(AV, VD, VE, VF)]
            Vm2, Vm1, V = Vm1, V, Vnew
            Wm2, Wm1, Sm1, Tm1, T2m1 = Wm1, W, Smask, T, T2
        s.iters = it
        # nawerk: kolommen van [X - Y | V_m] combineren tot vectoren in de nulruimte van A^T
        Z = [x ^ y for x, y in zip(X, Y)]
        return s.nullspace([Z, V])
    def nullspace(s, blocks):
        """kolommen van de blokken (n_rel-bits) en hun beelden onder A^T (ncols-bits); Gauss op de beelden geeft combinaties met beeld 0."""
        N = s.N
        cols = []
        for Bk in blocks:
            img = s.apply_T(Bk)
            # transponeer: kolom k als int over rijen
            colv = [0] * N; colimg = [0] * N
            for i, v in enumerate(Bk):
                while v:
                    lb = v & -v; colv[lb.bit_length() - 1] |= 1 << i; v ^= lb
            for j, u in enumerate(img):
                while u:
                    lb = u & -u; colimg[lb.bit_length() - 1] |= 1 << j; u ^= lb
            cols += list(zip(colimg, colv))
        piv = {}; null = []
        for img, vec in cols:
            while img:
                lb = img & -img
                if lb in piv:
                    pi, pv = piv[lb]; img ^= pi; vec ^= pv
                else:
                    piv[lb] = (img, vec); break
            if img == 0 and vec: null.append(vec)
        # onafhankelijke nulvectoren
        piv2 = {}; indep = []
        for v in null:
            w = v
            while w:
                lb = w & -w
                if lb in piv2: w ^= piv2[lb]
                else: piv2[lb] = w; break
            if w: indep.append(v)
        return indep
pr("# Ronde 23 idee 4: blok-Lanczos (Montgomery 1995, bekende techniek) over GF(2) in zuivere Python; blok = N-bits Python-ints, byte-tabellen voor de blokproducten")
pr("# Matrix uit code/siqs.py (54 en 60 cijfers, 2 processen naast de nice-10 RSA-100-run); gezocht x met A^T x = 0; B = A A^T; nawerk combineert [X - Y | V_m] tot echte nulvectoren.")
res = {}
for digits in (54, 60):
    if time.time() - t0 > 35: pr("  (tijdbudget: 60 cijfers overgeslagen)"); break
    N_, p, qv = S.random_semiprime(digits, random.Random(7 + digits))
    g, info = S.siqs(N_, verbose=False, seed=7 + digits)
    rels, F, fb = CAP['rels'], CAP['F'], CAP['fb']
    rowcols = []
    for X_, exps, extra in rels:
        rowcols.append([c for c, e in exps.items() if e & 1])
    nrel = len(rels); ncols = F + 1; wavg = sum(len(r) for r in rowcols) / nrel
    pr(f"\n=== {digits} cijfers: {nrel} relaties x {ncols} kolommen, gemiddeld rijgewicht {wavg:.1f}; dichte eliminatie (siqs.solve) {CAP['t_dense']:.2f} s")
    for N in (64, 256):
        if time.time() - t0 > 50: pr("  (tijdbudget)"); break
        t = time.time()
        try:
            L = Lanczos(rowcols, ncols, N=N, seed=digits)
            null = L.run()
        except RuntimeError as e:
            pr(f"  N = {N}: MISLUKT: {e}"); continue
        tl = time.time() - t
        # controle en factor
        ok = 0; fac = None
        for v in null:
            x = 0; i = 0; h = v
            while h:
                if h & 1:
                    for c in rowcols[i]: x ^= 1 << c
                h >>= 1; i += 1
            if x == 0: ok += 1
            if fac is None:
                f = factor_from_hist(rels, v, N_, fb)
                if f not in (None, 'FOUT'): fac = f
        pr(f"  N = {N}: {L.iters} iteraties (n/(N-1) = {nrel/(N-1):.1f}), {tl:.2f} s = B-toepassing {L.t_B:.2f} + inproducten {L.t_inner:.2f} + blok x matrix {L.t_mul:.2f} + selectie {L.t_sel:.2f}; "
           f"nulvectoren {len(null)} ({ok} exact gecontroleerd), factor {'ok' if fac in (p, qv) else fac}; tegen dicht {CAP['t_dense']:.2f} s: factor {CAP['t_dense']/tl:.2f}")
        res[(digits, N)] = (nrel, wavg, L.iters, tl, L.t_B, L.t_inner, L.t_mul, L.t_sel, CAP['t_dense'])
pr("\nExtrapolatie naar 100 cijfers (F = 30 000, n ~ 30 024 relaties, rijgewicht ~ 30; dicht ~ 13 min volgens 21.4, gestructureerd + dicht ~ 3,8 min volgens 22.3):")
pr("  Lanczos kost per iteratie ~ c_B * w * n (twee ijle passes) + c_v * n (inproducten en blokproducten, ~ 5 blokproducten + 3 inproducten), iteraties ~ n/(N - 0,76).")
for (digits, N), (nrel, wavg, iters, tl, tB, tI, tM, tS, td) in res.items():
    per_it = tl / iters; cB = tB / iters / (wavg * nrel); cV = (tI + tM) / iters / nrel
    n100 = 30024; w100 = 30.0; it100 = n100 / (N - 0.76)
    t100 = it100 * (cB * w100 * n100 + cV * n100 + tS / iters)
    pr(f"  uit {digits} cijfers, N = {N}: per iteratie {1e3*per_it:.1f} ms (B {1e3*tB/iters:.1f}, inproducten {1e3*tI/iters:.1f}, blokproducten {1e3*tM/iters:.1f}, selectie {1e3*tS/iters:.1f}); "
       f"c_B = {1e9*cB:.0f} ns per niet-nul, c_v = {1e9*cV:.0f} ns per rij -> 100 cijfers: {it100:.0f} iteraties x {1e3*(cB*w100*n100 + cV*n100 + tS/iters):.0f} ms = {t100/60:.1f} min")
pr("\nLezing: in zuivere Python is de binnenste bewerking van Lanczos een Python-niveau XOR per niet-nul (~100-200 ns), terwijl de dichte eliminatie per rij een bigint-XOR")
pr("van n bits op C-snelheid doet; daarom wint Lanczos hier pas bij grote n, en de winst is O(n^3/64) tegen O(w n^2 + n^2) -- met de gemeten constanten kantelt het rond n ~ 10^4.")
pr("Met N = 256 dalen de iteraties 4x maar de selectie (N^2-N^3 bitbewerkingen) groeit; de blokproducten blijven ~ n per blok. Zonder C blijft de algebra bij 100 cijfers minuten, niet seconden.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r23_04.txt', 'w').write('\n'.join(out) + '\n')
