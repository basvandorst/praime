"""Blok-Lanczos (Montgomery 1995) over GF(2) in zuivere Python; klasse overgenomen uit code/r23_04_lanczos.py (ronde 23.4), zonder het experiment."""
import random, time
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
