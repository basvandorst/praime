"""Round 202: the corners of D(delta) from Hardy-Littlewood for the affine pairs (n, kn + j).
Registration: writeup/data/study/preregister/round202.txt.  Usage: r202.py [B] [L] [C] [A]
 B: sum rule B_k(J) = sum_{j<=J} (1 - j/J) S_k(j) - J/2 -> -Lambda(k)/2   (closed form of S_k, sieve over j)
 L: line mass L_k on the primes, n in (1e6, 2e7], J = 64
 C: c_k = ln-mean of E(x)E(kx) on the primes to 1e9
 A: assembly table D(delta) against the Hardy-Littlewood pieces (closed forms)
Results: writeup/data/study/r202.json.  Memory: segments of 1e7 integers, < 300 MB."""
import sys, json, math, os
import numpy as np

EG = 0.5772156649015329
C2 = 0.6601618158468696          # twin prime constant prod_{p>2} p(p-2)/(p-1)^2
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study', 'r202.json')

def small_primes(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def mang(k):
    for p in range(2, k + 1):
        if k % p == 0:
            while k % p == 0: k //= p
            return math.log(p) if k == 1 else 0.0
    return 0.0

def seg_primes(lo, hi, base):
    """primes in [lo, hi), odd-only segmented sieve (2 added by hand)."""
    lo0 = lo
    lo = max(lo, 3) | 1
    if hi <= lo: return np.array([2], dtype=np.int64) if lo0 <= 2 < hi else np.zeros(0, dtype=np.int64)
    m = (hi - lo + 1) // 2
    s = np.ones(m, dtype=bool)
    for p in base[1:]:
        p = int(p)
        if p * p >= hi: break
        st = max(p * p, ((lo + p - 1) // p) * p)
        if st % 2 == 0: st += p
        s[(st - lo) // 2::p] = False
    pr = 2 * np.nonzero(s)[0].astype(np.int64) + lo
    if lo0 <= 2 < hi: pr = np.concatenate([[2], pr])
    return pr

# ---------- (B) singular series ----------
def Sk_array(k, J, pr):
    """S_k(j), j = 0..J: 1[(j,k)=1] S(jk), S(h) = 2 C2 prod_{p|h, p>2} (p-1)/(p-2) for even h, 0 for odd h."""
    f = np.ones(J + 1)
    ok = np.ones(J + 1, dtype=bool); ok[0] = False
    ck = 1.0
    for p in pr:
        p = int(p)
        if p > max(J, k): break
        if k % p == 0:
            ok[::p] = False
            if p > 2: ck *= (p - 1) / (p - 2)
        elif p > 2:
            f[p::p] *= (p - 1) / (p - 2)
    if k % 2: ok[1::2] = False          # jk must be even
    return np.where(ok, 2 * C2 * ck * f, 0.0)

def part_B(res):
    J = 10 ** 6
    pr = small_primes(J)
    out = {}
    for k in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15]:
        S = Sk_array(k, J, pr)
        row = {}
        for JJ in [10 ** 4, 10 ** 5, 10 ** 6]:
            j = np.arange(1, JJ + 1)
            row[str(JJ)] = float(np.sum((1 - j / JJ) * S[1:JJ + 1]) - JJ / 2)
        row['target'] = -mang(k) / 2
        row['mean_S'] = float(S[1:].mean())
        out[str(k)] = row
        print('B', k, {a: round(b, 5) for a, b in row.items()})
    res['B'] = out

def P_line(k, J, pr):
    """exact finite-J prediction of the line mass, sum_{|j|<=J} (1-|j|/J)(S_k(j) - (k/phi(k)) 1[(j,k)=1])."""
    S = Sk_array(k, J, pr)
    j = np.arange(0, J + 1); w = 1 - j / J
    phi = k
    for p in range(2, k + 1):
        if k % p == 0 and all(p % q for q in range(2, p)): phi = phi // p * (p - 1)
    cop = np.array([math.gcd(int(a), k) == 1 for a in j])
    t = w * (S - (k / phi) * cop)
    return float(2 * t[1:].sum() + t[0])

# ---------- (B') line mass on the primes ----------
def part_L(res):
    J = 64; N0 = 10 ** 6; N = 2 * 10 ** 7; c = 10 ** 6
    base = small_primes(14000)
    prs = small_primes(100)
    out = {}
    for k in range(2, 10):
        blocks = []
        for a in range(N0, N, c):                      # n in (a, a + c]
            lo = k * (a + 1) - 2 * J; hi = k * (a + c) + 2 * J + 1
            pr = seg_primes(lo, hi, base)
            lam = np.zeros(hi - lo); lam[pr - lo] = np.log(pr)
            cs = np.concatenate([[0.0], np.cumsum(lam)])
            b = cs[J:] - cs[:-J]                       # b[t] = sum_{i<J} lam[t+i]
            cb = np.concatenate([[0.0], np.cumsum(b)])
            tri = (cb[J:] - cb[:-J]) / J               # tri[t] = sum_d (1-|d|/J) lam[t+J-1+d]
            n = np.arange(a + 1, a + c + 1)
            W = tri[k * n - lo - (J - 1)]
            pn = seg_primes(a + 1, a + c + 1, base)
            ln = np.zeros(c); ln[pn - a - 1] = np.log(pn)
            blocks.append((float(np.mean(ln * W)), float(ln.mean()), float(W.mean())))
        B = np.array(blocks)
        Lb = B[:, 0] - B[:, 1] * B[:, 2]
        L = float(B[:, 0].mean() - B[:, 1].mean() * B[:, 2].mean())
        se = float(Lb.std(ddof=1) / math.sqrt(len(Lb)))
        P = P_line(k, J, prs)
        out[str(k)] = dict(L=L, L_blockmean=float(Lb.mean()), se=se, P_J=P, limit=-mang(k), z=(L - P) / se,
                           meanLam=float(B[:, 1].mean()), meanW=float(B[:, 2].mean()))
        print('L', k, {a_: round(b_, 4) for a_, b_ in out[str(k)].items()})
    res['L'] = out

# ---------- (C) covariance of the psi-error ----------
KS = [1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
def T(y):
    """sum_{j>=1} y^(-2j)/(2j(2j+1)) = -(1/2) ln(1 - y^-2) - y atanh(1/y) + 1;  T(1) = 1 - ln 2."""
    return 1 - math.log(2) if y == 1 else -0.5 * math.log(1 - y ** -2) - y * math.atanh(1 / y) + 1
def smooth(y): return -y * math.log(y) + (1 + EG) * y - math.log(2 * math.pi) + T(y)
def g(y): return sum(mang(n) * (y / n - 1) for n in range(2, int(math.floor(y + 1e-12)) + 1)) + smooth(y)

def psi_at(q, X=10 ** 9, seg=10 ** 7):
    """psi(q) (prime powers included) for a sorted float array q <= X."""
    base = small_primes(int(X ** 0.5) + 1)
    psi = np.zeros(len(q)); carry = 0.0
    for lo in range(0, X + 1, seg):
        hi = min(lo + seg, X + 1)
        pr = seg_primes(lo, hi, base)
        cs = np.concatenate([[0.0], np.cumsum(np.log(pr))])
        i0 = np.searchsorted(q, lo, 'left'); i1 = np.searchsorted(q, hi, 'left')
        psi[i0:i1] = carry + cs[np.searchsorted(pr, q[i0:i1], 'right')]
        carry += cs[-1]
    pw = []                                             # prime powers p^a, a >= 2
    for p in base:
        p = int(p); v = p * p
        while v <= X: pw.append((v, math.log(p))); v *= p
    pw.sort()
    pv = np.array([a for a, _ in pw], dtype=float); pc = np.concatenate([[0.0], np.cumsum([b for _, b in pw])])
    return psi + pc[np.searchsorted(pv, q, 'right')]

def part_C(res):
    X = 10 ** 9
    u = math.log(1e4) + 1e-4 * np.arange(0, 200000)
    x = np.exp(u); x = x[x <= X / 13]
    allq = np.concatenate([k * x for k in KS])
    order = np.argsort(allq)
    ps = np.empty(len(allq)); ps[order] = psi_at(allq[order], X)
    E = ((ps - allq) / np.sqrt(allq)).reshape(len(KS), len(x))
    out = {'npoints': len(x), 'lnrange': float(u[len(x) - 1] - u[0])}
    c = {}
    nb = 12; idx = np.array_split(np.arange(len(x)), nb)
    for i, k in enumerate(KS):
        prod = E[0] * E[i]
        bm = np.array([prod[s].mean() for s in idx])
        c[k] = float(prod.mean())
        out['c_%g' % k] = dict(c=c[k], pred=g(k) / math.sqrt(k), se=float(bm.std(ddof=1) / math.sqrt(nb)),
                               half1=float(prod[:len(x) // 2].mean()), half2=float(prod[len(x) // 2:].mean()))
        print('C', k, {a: round(b, 6) for a, b in out['c_%g' % k].items()})
    G = {k: math.sqrt(k) * c[k] for k in KS}
    for k in range(2, 13):
        A = G[k + 1] - 2 * G[k] + G[k - 1] - (smooth(k + 1) - 2 * smooth(k) + smooth(k - 1))
        out['A_%d' % k] = dict(A=A, target=mang(k) / k)
        print('A', k, round(A, 5), round(mang(k) / k, 5))
    for k in [1.5, 2.5, 3.5]:
        A = G[k + .5] - 2 * G[k] + G[k - .5] - (smooth(k + .5) - 2 * smooth(k) + smooth(k - .5))
        out['Ahalf_%g' % k] = dict(A=A, target=0.0)
        print('Ahalf', k, round(A, 5))
    res['C'] = out

# ---------- assembly ----------
def part_A(res):
    rows = []
    for d in [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.3, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 3.3, 3.7, 4.0, 4.1]:
        y = 1 + d
        Jy = sum(mang(n) * (y / n - 1) for n in range(2, int(y) + 1))
        D = math.log(1 / d) - EG - math.log(2 * math.pi) + 2 * math.log(y) + (2 + d) / d * math.log(1 + d / 2) - 2 / d * Jy
        Dg = ((1 + y) * g(1) - 2 * g(y)) / d
        V0 = math.log(1 / d) + 1 - EG - math.log(2 * math.pi)
        V1 = math.log(1 / d) - EG - math.log(2 * math.pi) + y / d * math.log(y)
        lines = -2 / d * Jy
        gold = (1 + y) / d * math.log((1 + y) / 2) - y / d * math.log(y)
        bg = 2 * math.log(y)
        rows.append(dict(delta=d, D=D, D_from_g=Dg, V0=V0, V1=V1, V1_lines=V1 + lines, V1_lines_gold=V1 + lines + gold,
                         all=V1 + lines + gold + bg))
        print('A', d, *[round(v, 5) for v in list(rows[-1].values())[1:]])
    res['assembly'] = rows

if __name__ == '__main__':
    parts = sys.argv[1:] or ['B', 'L', 'C', 'A']
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for p in parts:
        {'B': part_B, 'L': part_L, 'C': part_C, 'A': part_A}[p](res)
        json.dump(res, open(OUT, 'w'), indent=1)
