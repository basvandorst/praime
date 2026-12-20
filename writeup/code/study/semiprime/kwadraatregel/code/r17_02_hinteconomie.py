# Ronde 17, idee 2: hint-economie. Welke hintbits zijn het meest waard: b-bits, d-bits, p-bits (brute) of p-bits via Coppersmith?
import sys, math, random, time
sys.path.insert(0, '.')
from fractions import Fraction
from r14_common import miller_rabin
T0 = time.time()
random.seed(17)
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# ---------- LLL (Fractions, exact) ----------
def lll(B, delta=Fraction(3, 4)):
    B = [list(map(Fraction, r)) for r in B]
    n = len(B); dimv = len(B[0])
    def dot(u, v): return sum(u[i] * v[i] for i in range(dimv))
    def gs():
        Bs = []; mu = [[Fraction(0)] * n for _ in range(n)]; Nn = []
        for i in range(n):
            v = B[i][:]
            for j in range(i):
                mu[i][j] = dot(B[i], Bs[j]) / Nn[j]
                v = [v[t] - mu[i][j] * Bs[j][t] for t in range(dimv)]
            Bs.append(v); Nn.append(dot(v, v))
        return Bs, mu, Nn
    Bs, mu, Nn = gs(); k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                B[k] = [B[k][t] - q * B[j][t] for t in range(dimv)]
                for i in range(j): mu[k][i] -= q * mu[j][i]
                mu[k][j] -= q
        if Nn[k] >= (delta - mu[k][k - 1] ** 2) * Nn[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bs, mu, Nn = gs(); k = max(k - 1, 1)
    return [[int(x) for x in r] for r in B]

# ---------- polynoomhulp ----------
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] += x * y
    return r
def peval(c, x):
    r = 0
    for a in reversed(c): r = r * x + a
    return r
def pderiv(c): return [i * c[i] for i in range(1, len(c))]
def int_roots(c, X):
    """gehele wortels van c in [-X, X]: Newton met gehele getallen vanuit meerdere startpunten + exacte controle"""
    while c and c[-1] == 0: c = c[:-1]
    roots = set()
    d = pderiv(c)
    for x0 in (-X, -X // 2, 0, X // 2, X):
        x = x0
        for _ in range(200):
            fx = peval(c, x)
            if fx == 0: break
            dx = peval(d, x)
            if dx == 0: break
            step = -fx // dx if fx * dx > 0 else (-fx) // dx
            # exacte afgeronde Newtonstap
            step = round(Fraction(-fx, dx))
            if step == 0: break
            x += step
            if abs(x) > 4 * X: break
        for y in (x - 2, x - 1, x, x + 1, x + 2):
            if abs(y) <= X and peval(c, y) == 0: roots.add(y)
    return sorted(roots)
def pgcd_linear_root(a, b):
    """ggd over Q van twee polynomen; geeft wortel als ggd lineair is"""
    A = [Fraction(x) for x in a]; Bq = [Fraction(x) for x in b]
    def strip(p):
        while p and p[-1] == 0: p = p[:-1]
        return p
    A, Bq = strip(A), strip(Bq)
    while Bq:
        # rest van A mod B
        R = A[:]
        while len(R) >= len(Bq) and R:
            coef = R[-1] / Bq[-1]; sh = len(R) - len(Bq)
            for i in range(len(Bq)): R[sh + i] -= coef * Bq[i]
            R = strip(R[:-1])
        A, Bq = Bq, R
    if len(A) == 2:
        r = -A[0] / A[1]
        if r.denominator == 1: return int(r)
    return None

def coppersmith_p(m, p0, X, h=3, t=None):
    """p = p0 + x, |x| < X, p | m, p ~ sqrt(m). Howgrave-Graham-rooster van x^i m^{h-j} f^j."""
    if t is None: t = h - 1
    f = [p0, 1]
    polys = []
    fj = [1]
    for j in range(h + 1):
        polys.append([c * m ** (h - j) for c in fj])
        fj = pmul(fj, f)
    fh = polys[-1]  # f^h
    for i in range(1, t + 1):
        polys.append([0] * i + fh)
    dim = len(polys); deg = max(len(p) for p in polys)
    B = [[(p[k] if k < len(p) else 0) * X ** k for k in range(deg)] for p in polys]
    R = lll(B)
    cands = []
    for row in R[:4]:
        c = [row[k] // X ** k for k in range(deg)]
        cands.append(c)
    for c in cands:
        for x in int_roots(c, X):
            p = p0 + x
            if p > 1 and m % p == 0: return p, dim
    r = pgcd_linear_root(cands[0], cands[1])
    if r is not None and abs(r) <= X and m % (p0 + r) == 0: return p0 + r, dim
    return None, dim

def rand_prime(bits):
    while True:
        p = random.getrandbits(bits) | (1 << (bits - 1)) | 1
        if miller_rabin(p): return p

# ---------- toets Coppersmith ----------
pr("=== Idee 2: hint-economie (ronde 17) ===")
pr("Coppersmith/Howgrave-Graham, pure-Python LLL (Fractions).")
pr("Theoretische X-grens (Howgrave): h=2,t=1 (dim 4): X < m^(1/6); h=3,t=2 (dim 6): X < m^(1/5); h=4,t=3 (dim 8): X < m^(3/14).")
pr("Algemeen (t=h-1, dim 2h): X < m^((h-1)/(2(2h-1))) -> 1/4 voor h->oo. Met dim<=8 is ~57 % van p's topbits nodig; 55 % vraagt h>=6 (dim 12), 50 % de limiet h->oo.")
for frac, h, N in ((0.60, 3, 12), (0.57, 4, 4)):
    ok = 0; tt = time.time(); fails = 0
    for _ in range(N):
        p = rand_prime(133); q = rand_prime(133)
        if p > q: p, q = q, p
        m = p * q
        kb = math.ceil(frac * p.bit_length()); unk = p.bit_length() - kb
        X = 1 << unk
        p0 = (p >> unk) << unk
        # centreer: p = p0 + x met 0 <= x < X; gebruik middenpunt zodat |x| < X/2
        p0c = p0 + X // 2
        got, dim = coppersmith_p(m, p0c, X // 2, h=h)
        if got == p: ok += 1
    pr(f"p,q 40 cijfers (133 bits), {kb}/{p.bit_length()} = {100*kb/p.bit_length():.1f} % topbits van p bekend, h={h} (dim {2*h}): {ok}/{N} gevonden, {time.time()-tt:.1f} s")
    if time.time() - T0 > 24: pr('  (tijdslimiet: volgende fracties overgeslagen)'); break

# RSA-100
p_r = 37975227936943673922808872755445627854565536638199
q_r = 40094690950920881030683735292761468389214899724061
m_r = p_r * q_r
assert miller_rabin(p_r) and miller_rabin(q_r)
tt = time.time()
kb = int(0.60 * p_r.bit_length()); unk = p_r.bit_length() - kb; X = 1 << unk
p0 = ((p_r >> unk) << unk) + X // 2
got, dim = coppersmith_p(m_r, p0, X // 2, h=3)
pr(f"RSA-100 (p {p_r.bit_length()} bits), 60 % topbits bekend ({kb} bits, {unk} onbekend): {'p gevonden' if got==p_r else 'MISLUKT'} in {time.time()-tt:.2f} s, dim {dim}")

# ---------- tabel hintbits per regime ----------
pr("")
pr("Bits nodig per hinttype om onder 10^9 resterende stappen te komen (W <= 1e9):")
pr("  b-bits: W_b(k) = b^2/(f 2^k);  d-bits: W_d(k) = d/2^k, d = f - ceil(sqrt(m));  p-bits brute: 2^(log2 p - k);  Coppersmith: ceil(0.5*log2 p)+marge (h->oo), praktisch 0.57*log2 p bij dim 8.")
regimes = [("A", 31522823, 31722811), ("D", 10000019, 100000007), ("B", 1000003, 1000000007), ("C", 1009, 1000000000039), ("RSA-100", p_r, q_r)]
pr(f"{'regime':8} {'log2 m':7} {'log2 b':7} {'log2 d':7} {'b-bits':7} {'d-bits':7} {'p-brute':8} {'Copp.50%':9} {'Copp.57%':9}")
def need(W0):
    # kleinste k met W0/2^k <= 1e9
    if W0 <= 1e9: return 0
    return math.ceil(math.log2(W0 / 1e9))
for naam, p, q in regimes:
    m = p * q; f = (p + q) // 2; b = (q - p) // 2
    d = f - math.isqrt(m - 1) - 1 if False else f - (math.isqrt(m) + (0 if math.isqrt(m) ** 2 == m else 1))
    Wb = b * b / f; Wd = max(d, 1)
    kb_ = need(Wb); kd_ = need(Wd); kp_ = need(p)
    lp = p.bit_length()
    pr(f"{naam:8} {m.bit_length():7} {b.bit_length():7} {max(d,1).bit_length():7} {kb_:7} {kd_:7} {kp_:8} {math.ceil(0.5*lp):9} {math.ceil(0.57*lp):9}")
pr("")
pr("Lezing: d-bits zijn per bit het meest waard (d = b^2/(2 sqrt m) heeft minder onbekende bits dan b, en elke d-bit halveert de hyperbool in f);")
pr("b-bits en d-bits verschillen slechts ~1 bit (W_b = b^2/f ~ 2d); p-bits brute zijn het minst waard, maar p-bits zijn de enige die een polynomiaal algoritme toelaten:")
pr("vanaf ~57 % (dim 8) resp. 50 % (grote roosters) van p's bits is de rest gratis. Voor RSA-100: 125 b-bits of 123 d-bits tegenover 83-95 p-bits.")
pr(f"Totale looptijd {time.time()-T0:.1f} s")
open('../results/r17_02.txt', 'w').write('\n'.join(out) + '\n')
