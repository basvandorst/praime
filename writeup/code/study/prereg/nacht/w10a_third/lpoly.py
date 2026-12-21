"""lpoly.py (21 Dec 2026): the class counts N_k(a) = #{P irreducible, deg P = k, P = a mod m} for a prime modulus m of
degree D over F_2 computed from the L-polynomials of the characters mod m (no prime of degree >= D is ever touched),
checked against the sieve; the identity "cross-degree third cumulant = triple sum of character sums over
chi1 chi2 chi3 = 1"; and a census of real inverse zeros (+-sqrt 2) per modulus at D = 13, correlated with the
per-modulus residual of the three-cumulant model (q13.txt from fourth.c).

  L(u, chi) = sum_{deg f < D} chi(f) u^deg f  (monic f; chi != 1), = prod_i (1 - alpha_i u), alpha_1 = 1 (q = 2: every
  character is even), |alpha_i| = sqrt 2 otherwise.  psi_chi(k) = sum_{deg f = k} Lambda(f) chi(f) = -sum_i alpha_i^k.
  c_chi(k) = sum_{deg P = k} chi(P) = (1/k) [psi_chi(k) - sum_{d | k, d > 1} (k/d) c_{chi^d}(k/d)].
  N_k(a) = (1/Phi) sum_chi conj(chi(a)) c_chi(k), Phi = 2^D - 1.
Usage: python3 lpoly.py            (checks at D = 7, 8; census at D = 13 reads q13.txt in the scratch folder)"""
import sys, os, numpy as np
from math import gcd

def deg(x): return x.bit_length() - 1
def pmod(a, m):
    dm = deg(m)
    while a and deg(a) >= dm: a ^= m << (deg(a) - dm)
    return a
def pmul(a, b, m):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
    return pmod(r, m)
def sieve_primes(nmax):
    size = 1 << (nmax + 1); comp = bytearray(size)
    for d in range(1, nmax // 2 + 1):
        for p in range(1 << d, 2 << d):
            if comp[p]: continue
            for e in range(d, nmax - d + 1):
                for q in range(1 << e, 2 << e): comp[pmul_noreduce(p, q)] = 1
    return comp
def pmul_noreduce(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
    return r
def irreducibles(comp, d): return [p for p in range(1 << d, 2 << d) if not comp[p]]

def logtable(m, D):
    Phi = (1 << D) - 1
    # find a generator: t or small polys; order must be Phi
    fac = []; x = Phi; p = 2
    while p * p <= x:
        if x % p == 0:
            fac.append(p)
            while x % p == 0: x //= p
        p += 1
    if x > 1: fac.append(x)
    def order_ok(g):
        for f in fac:
            e = Phi // f; r = 1; b = g; ee = e
            while ee:
                if ee & 1: r = pmul(r, b, m)
                b = pmul(b, b, m); ee >>= 1
            if r == 1: return False
        return True
    g = 2
    while not order_ok(g): g += 1
    log = np.full(1 << D, -1, dtype=np.int64); x = 1
    for L in range(Phi):
        log[x] = L; x = pmul(x, g, m)
    return log, Phi

def class_counts_from_L(m, D, kmax):
    log, Phi = logtable(m, D)
    # coefficient table c_d(j) = sum_{deg f = d} omega^{j log f}: DFT over log of the degree-d indicator
    coef = np.zeros((D, Phi), dtype=complex)
    for d in range(D):
        ind = np.zeros(Phi);
        for f in range(1 << d, 2 << d): ind[log[f]] += 1
        coef[d] = np.fft.fft(ind)           # index j: sum_L ind[L] e^{-2 pi i j L / Phi} = chi_{-j}; a relabelling, harmless
    # Newton: L_j(u) = sum_d coef[d, j] u^d = prod (1 - alpha u): e_d = (-1)^d coef[d]
    e = np.array([((-1) ** d) * coef[d] for d in range(D)])   # e_0 = 1 (coef[0] = 1 for every j)
    # power sums p_k for k = 1..kmax (degree D-1 polynomial: e_d = 0 for d >= D)
    p = np.zeros((kmax + 1, Phi), dtype=complex)
    for k in range(1, kmax + 1):
        s = np.zeros(Phi, dtype=complex)
        for i in range(1, min(k, D - 1) + 1):
            s += ((-1) ** (i - 1)) * e[i] * (p[k - i] if k - i > 0 else k)
        p[k] = s
    psi = -p                                 # for j != 0; for j = 0 (trivial character) handled separately
    # trivial character: psi_0(k) = sum_{deg f = k, m !| f} Lambda(f) = 2^k - D [D | k]
    ks = np.arange(kmax + 1)
    psi[:, 0] = 2.0 ** ks - D * (ks % D == 0)
    psi[0, 0] = 0
    c = np.zeros((kmax + 1, Phi), dtype=complex)
    idx = np.arange(Phi)
    for k in range(1, kmax + 1):
        s = psi[k].copy()
        for d in range(2, k + 1):
            if k % d == 0:
                s -= (k // d) * c[k // d][(idx * d) % Phi]
        c[k] = s / k
    # N_k(a) = (1/Phi) sum_j conj(chi_j(a)) c_j(k): with coef built by fft (sign -), the matching inverse is ifft
    N = {}
    for k in range(D, kmax + 1):
        vals = np.fft.ifft(c[k]).real          # value at log position L -> class with log L
        Nk = np.zeros(1 << D)
        Nk[np.nonzero(log >= 0)] = vals[log[log >= 0]]
        N[k] = Nk
    return N, c, log, Phi

def brute_counts(m, D, kmax, comp):
    N = {k: np.zeros(1 << D) for k in range(D, kmax + 1)}
    for k in range(D, kmax + 1):
        for P in irreducibles(comp, k): N[k][pmod(P, m)] += 1
    return N

def main():
    out = []
    for D in (7, 8):
        kmax = D + 5
        comp = sieve_primes(kmax)
        ms = irreducibles(comp, D)[:3]
        for m in ms:
            N, c, log, Phi = class_counts_from_L(m, D, kmax)
            B = brute_counts(m, D, kmax, comp)
            err = max(np.abs(N[k][1:] - B[k][1:]).max() for k in range(D, kmax + 1))   # class 0 holds m itself at k = D
            # identity: (1/Phi) sum_a dN_k dN_k' dN_k'' = (1/Phi^3) sum_{j1+j2+j3 = 0, all != 0} c_j1(k) c_j2(k') c_j3(k'')
            k1, k2, k3 = D, D + 1, D + 2
            units = log >= 0
            dN = [B[k][units] - B[k][units].mean() for k in (k1, k2, k3)]
            lhs = (dN[0] * dN[1] * dN[2]).mean()
            # right side via the convolution theorem: sum_{j1+j2+j3=0} = sum_L (ifft c_k1)(L) (ifft c_k2)(L) (ifft c_k3)(L) * Phi^2 ... use direct dft
            v = [np.fft.ifft(c[k]).real for k in (k1, k2, k3)]
            rhs_all = (v[0] * v[1] * v[2]).mean() * 1.0   # includes j = 0 terms: equals (1/Phi) sum_a N N N
            rhs = ((v[0] - v[0].mean()) * (v[1] - v[1].mean()) * (v[2] - v[2].mean())).mean()
            out.append(f"D={D} m={m:#b} Phi={Phi}: max |N_L - N_sieve| = {err:.2e}; third mixed moment over classes {lhs:+.6f}, from character triple sum {rhs:+.6f}")
    print("\n".join(out))
    # census of real inverse zeros at D = 13
    D = 13; kmax = D
    q = os.path.join(os.environ.get("LINDIR", "/tmp/claude-1000/s/547778661442/scratchpad/lin"), "q13.txt")
    if not os.path.exists(q):
        print("no q13.txt; census skipped"); return
    rows = {}
    for line in open(q):
        parts = line.split('|'); m = int(parts[0].split()[0])
        rows[m] = {int(p.split()[0]): [float(x) for x in p.split()[1:]] for p in parts[1:]}
    comp = sieve_primes(D)
    res = []
    r2 = 1 / np.sqrt(2)
    for m in irreducibles(comp, D):
        if m not in rows: continue
        log, Phi = logtable(m, D)
        coef = np.zeros((D, Phi), dtype=complex)
        for d in range(D):
            ind = np.zeros(Phi)
            np.add.at(ind, log[1 << d: 2 << d], 1)
            coef[d] = np.fft.fft(ind)
        u = r2 ** np.arange(D)
        Lp = (coef * u[:, None]).sum(axis=0); Lm = (coef * (u * (-1) ** np.arange(D))[:, None]).sum(axis=0)
        nplus = int((np.abs(Lp[1:]) < 1e-7).sum()); nminus = int((np.abs(Lm[1:]) < 1e-7).sum())
        # per-modulus residual of the 3-cumulant model at j = 4, 5: (E_obs - E_M3)/E_M3
        r = {j: (rows[m][D + j][0] - rows[m][D + j][2]) / rows[m][D + j][2] for j in (3, 4, 5)}
        res.append((m, nplus, nminus, r[3], r[4], r[5]))
    res = np.array(res, dtype=float)
    print(f"\nD = 13 census over {len(res)} moduli: characters with inverse zero +sqrt2: mean {res[:,1].mean():.2f} (max {int(res[:,1].max())}),"
          f" -sqrt2: mean {res[:,2].mean():.2f} (max {int(res[:,2].max())})")
    for col, name in ((3, 'j=3'), (4, 'j=4'), (5, 'j=5')):
        for zc, zn in ((1, '+sqrt2'), (2, '-sqrt2')):
            x = res[:, zc]; y = res[:, col]
            cc = np.corrcoef(x, y)[0, 1] if x.std() > 0 else float('nan')
            g0 = y[x == 0].mean() if (x == 0).any() else float('nan'); g1 = y[x > 0].mean() if (x > 0).any() else float('nan')
            print(f"  residual {name} vs #{zn} zeros: corr {cc:+.3f}; mean residual with none {g0:+.4f} ({int((x==0).sum())}), with some {g1:+.4f} ({int((x>0).sum())})")

if __name__ == "__main__":
    main()
