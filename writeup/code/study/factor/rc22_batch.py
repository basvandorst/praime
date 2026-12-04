"""
RC22: attack the SIEVEABILITY wall. Small CFRAC values + Bernstein BATCH smoothness (no sieve, no periodicity).

CFRAC: CF of sqrt(kN). Recurrence (m,d,a); A_{i-1}^2 == (-1)^i d_i (mod N); d_i < 2 sqrt(kN).
Test d_i for B-smoothness two ways:
  (a) trial division  (classical CFRAC cost)
  (b) Bernstein batch: z=prod(FB primes, squarefree); remainder tree r_i=z mod d_i; smooth-part=
      gcd(d_i, r_i^(2^e) mod d_i), 2^e>=log2 d_i; d_i smooth iff ==d_i.
Collect relations, GF(2) nullspace, gcd -> factor. Compare cost/relation of (a),(b),SIQS across N.
"""
import math, random, time, sys
from math import isqrt, gcd, log, log2
sys.path.insert(0, '.')
from siqs import primes_upto, legendre

# ---------------- CFRAC relation generator ----------------
def cfrac_candidates(N, k, nmax):
    """Yield (A_i mod N, dsigned) with A^2 == dsigned (mod N), |dsigned| = d_{i+1} < 2 sqrt(kN).
       dsigned carries the (-1)^i sign. Stops after nmax steps or period close."""
    kN = k * N
    a0 = isqrt(kN)
    if a0 * a0 == kN:
        return
    m, d, a = 0, 1, a0
    Aprev, Acur = 1, a0 % N          # A_{-1}=1, A_0=a0
    out = []
    for i in range(nmax):
        m = d * a - m
        d = (kN - m * m) // d
        a = (a0 + m) // d
        # now d == d_{i+1}; A_i == Acur ; identity A_i^2 - kN B_i^2 = (-1)^{i+1} d_{i+1}
        sign = -1 if ((i + 1) & 1) else 1
        out.append((Acur, sign * d))
        Aprev, Acur = Acur, (a * Acur + Aprev) % N
        if d == 1 and i > 0:        # period closed; CF of sqrt repeats, no new info
            break
    return out

# ---------------- smoothness detectors ----------------
def trial_smooth(vals, primes):
    """Return list of factorizations (dict p->e) or None per value; also op-count proxy."""
    res = []
    ops = 0
    for v in vals:
        n = abs(v); f = {}
        for p in primes:
            ops += 1
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p; e += 1
                f[p] = e
                if n == 1: break
        res.append(f if n == 1 else None)
    return res, ops

def product_tree(xs):
    """bottom-up product tree; return list of levels (level0=leaves)."""
    level = list(xs)
    tree = [level]
    while len(level) > 1:
        nxt = []
        for i in range(0, len(level) - 1, 2):
            nxt.append(level[i] * level[i + 1])
        if len(level) & 1:
            nxt.append(level[-1])
        tree.append(nxt)
        level = nxt
    return tree

def remainder_tree(z, tree):
    """Given big z and the product tree of leaves, return [z mod leaf_i] for all leaves."""
    # top-down: r at root = z mod root
    top = tree[-1][0]
    cur = [z % top]
    for lvl in range(len(tree) - 2, -1, -1):
        below = tree[lvl]
        nxt = [0] * len(below)
        # each node at level lvl+1 is product of two (or carried one) below
        parent = tree[lvl + 1]
        pi = 0
        i = 0
        while i < len(below):
            if i + 1 < len(below) and pi < len(parent):
                r = cur[pi]
                nxt[i] = r % below[i]
                nxt[i + 1] = r % below[i + 1]
                i += 2; pi += 1
            else:
                # carried single
                nxt[i] = cur[pi] % below[i]
                i += 1; pi += 1
    return cur  # placeholder; replaced below

def batch_smooth_parts(vals, zprod):
    """Bernstein: smooth-part of each |v| w.r.t. squarefree product zprod.
       Returns list of smooth-parts (int). |v| is FB-smooth iff smoothpart==|v|."""
    xs = [abs(v) if abs(v) > 1 else 2 for v in vals]  # avoid 0/1 leaves
    # product tree
    tree = product_tree(xs)
    # remainder tree (top-down), careful reconstruction of parent index mapping
    n = len(xs)
    # recompute remainders level by level using the SAME pairing rule as product_tree
    cur = [zprod % tree[-1][0]]
    for lvl in range(len(tree) - 2, -1, -1):
        below = tree[lvl]
        parent_vals = cur
        nxt = [0] * len(below)
        pi = 0; i = 0
        while i < len(below):
            if i + 1 <= len(below) - 1 and not (i == len(below) - 1):
                # pair (i,i+1) -> parent pi  (mirror product_tree: pairs while two remain)
                nxt[i] = parent_vals[pi] % below[i]
                nxt[i + 1] = parent_vals[pi] % below[i + 1]
                i += 2; pi += 1
            else:
                nxt[i] = parent_vals[pi] % below[i]
                i += 1; pi += 1
        cur = nxt
    rems = cur  # r_i = zprod mod x_i
    parts = []
    for x, r in zip(xs, rems):
        if r == 0:
            # x divides zprod entirely over some primes; fall back: gcd chain
            g = gcd(x, zprod % x) if (zprod % x) else x
            parts.append(_grow(x, zprod % x))
            continue
        parts.append(_grow(x, r))
    return parts

def _grow(x, r):
    """smooth-part = gcd(x, r^(2^e) mod x), 2^e >= bitlen(x)."""
    if r == 0:
        r = x  # everything divides
    e = max(1, (x.bit_length()).bit_length())  # 2^e >= bitlen(x) >= max prime exponent
    t = r % x
    for _ in range(e):
        t = (t * t) % x
    return gcd(x, t)

# ---------------- GF(2) solve (reuse pattern) ----------------
def factor_over(primes_set, v):
    n = abs(v); f = {}
    for p in primes_set:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p; e += 1
            f[p] = e
            if n == 1: break
    return f if n == 1 else None

def gf2_solve(relations, N):
    """relations: list of (A, factordict, sign). Find subset with all-even exps -> gcd."""
    idx = {}
    for A, f, sgn in relations:
        if sgn < 0: idx.setdefault(-1, len(idx))
        for p in f: idx.setdefault(p, len(idx))
    m = len(relations)
    def mask(f, sgn):
        mm = 0
        if sgn < 0 and (-1) in idx: mm |= 1 << idx[-1]
        for p, e in f.items():
            if e & 1: mm |= 1 << idx[p]
        return mm
    rows = [(mask(f, sgn) << m) | (1 << i) for i, (A, f, sgn) in enumerate(relations)]
    piv = {}
    for r in rows:
        cur = r; hp = cur >> m
        while hp:
            l = hp.bit_length() - 1
            if l in piv:
                cur ^= piv[l]; hp = cur >> m
            else:
                piv[l] = cur; break
    for r in rows:
        cur = r; hp = cur >> m
        while hp:
            l = hp.bit_length() - 1
            if l in piv and piv[l] != cur:
                cur ^= piv[l]; hp = cur >> m
            else:
                break
        if (cur >> m) == 0:
            sub = cur & ((1 << m) - 1)
            if not sub: continue
            ids = [i for i in range(m) if (sub >> i) & 1]
            x = 1; yexp = {}
            for i in ids:
                A, f, sgn = relations[i]
                x = x * A % N
                for p, e in f.items(): yexp[p] = yexp.get(p, 0) + e
            y = 1
            for p, e in yexp.items():
                y = y * pow(p, e // 2, N) % N
            for c in (gcd(x - y, N), gcd(x + y, N)):
                if 1 < c < N:
                    return c
    return None

# ---------------- driver ----------------
def rprime(bits, rng):
    from sympy import isprime
    while True:
        x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if isprime(x): return x

def build_fb(N, B, k):
    """FB primes p<=B with (kN|p)=1 (so d_i can be divisible by p); include 2."""
    kN = k * N
    fb = [2]
    for p in primes_upto(B):
        if p == 2: continue
        if legendre(kN % p, p) == 1:
            fb.append(p)
    return fb

def collect_cfrac(N, B, k, nmax):
    fb = build_fb(N, B, k)
    fbset = fb
    cands = cfrac_candidates(N, k, nmax)
    return fb, cands

if __name__ == "__main__":
    rng = random.Random(22)
    print("== RC22: CFRAC small values + Bernstein BATCH smoothness vs trial-division ==\n")

    # ---- P22-1: correctness end-to-end on several N ----
    print("[P22-1] correctness: CFRAC + batch smoothness factors N end-to-end")
    for bits in (12, 16, 20, 24):
        N = rprime(bits, rng) * rprime(bits, rng)
        B = int(math.exp(0.5 * math.sqrt(math.log(N) * math.log(math.log(N))))) * 3 + 30
        k = 1
        fb, cands = collect_cfrac(N, B, k, nmax=6000)
        zprod = 1
        for p in fb: zprod *= p
        vals = [d for (A, d) in cands]
        parts = batch_smooth_parts(vals, zprod)
        rels = []
        for (A, d), part in zip(cands, parts):
            if part == abs(d):               # batch says FB-smooth
                f = factor_over(fb, d)       # get exponents (verify)
                if f is not None:
                    rels.append((A, f, 1 if d > 0 else -1))
        f = gf2_solve(rels, N)
        ok = bool(f and N % f == 0 and 1 < f < N)
        print(f"  {2*bits}b N={N} B={B} |FB|={len(fb)} cands={len(cands)} rels={len(rels)} "
              f"-> factor={f} OK={ok}")
    print()

    # ---- P22-2: SIZE axis -- CFRAC yield/candidate vs QS yield/candidate at matched (N,B) ----
    print("[P22-2] size axis: CFRAC vs QS smooth-yield PER CANDIDATE at matched (N,B)")
    from siqs import tonelli, modinv
    def qs_candidates(N, M):
        m = isqrt(N) + 1
        return [((m + x), (m + x) ** 2 - N) for x in range(1, M + 1)]
    for bits in (20, 26, 32):
        N = rprime(bits, rng) * rprime(bits, rng)
        B = int(math.exp(0.5 * math.sqrt(math.log(N) * math.log(math.log(N))))) * 4 + 40
        fb = build_fb(N, B, 1)
        zprod = 1
        for p in fb: zprod *= p
        # CFRAC
        cands = cfrac_candidates(N, 1, 4000)
        cvals = [d for (A, d) in cands]
        cparts = batch_smooth_parts(cvals, zprod)
        c_sm = sum(1 for d, p in zip(cvals, cparts) if p == abs(d))
        c_geo = math.exp(sum(math.log(abs(d)) for d in cvals if abs(d) > 1) / max(1, len(cvals)))
        # QS (same count of candidates)
        qc = qs_candidates(N, len(cands))
        qvals = [v for (_, v) in qc]
        # QS FB needs (N|p)=1
        qfb = [2] + [p for p in primes_upto(B) if p != 2 and legendre(N % p, p) == 1]
        qz = 1
        for p in qfb: qz *= p
        qparts = batch_smooth_parts(qvals, qz)
        q_sm = sum(1 for v, p in zip(qvals, qparts) if p == abs(v))
        q_geo = math.exp(sum(math.log(abs(v)) for v in qvals if abs(v) > 1) / max(1, len(qvals)))
        n = len(cands)
        cy = c_sm / max(1, n); qy = q_sm / max(1, n)
        print(f"  {2*bits}b N~2^{log2(N):.0f} B={B} |FB|c={len(fb)}/q={len(qfb)} cands={n}: "
              f"CFRAC yield={cy:.4f} (geo|V|~2^{log2(c_geo):.1f})  "
              f"QS yield={qy:.4f} (geo|V|~2^{log2(q_geo):.1f})  "
              f"CFRAC/QS={cy/qy if qy>0 else float('inf'):.2f}x")
    print()

    # ---- P22-3: SIEVEABILITY axis -- cost/relation: batch vs trial vs SIQS ----
    print("[P22-3] sieveability axis: wall-time per relation -- CFRAC+batch vs CFRAC+trial vs SIQS")
    from rc16b_fast import siqs_fast
    for bits in (24, 30, 36, 42):
        N = rprime(bits, rng) * rprime(bits, rng)
        B = int(math.exp(0.5 * math.sqrt(math.log(N) * math.log(math.log(N))))) * 4 + 40
        fb = build_fb(N, B, 1)
        zprod = 1
        for p in fb: zprod *= p
        nmax = 20000
        cands = cfrac_candidates(N, 1, nmax)
        cvals = [d for (A, d) in cands]
        # batch
        t0 = time.perf_counter()
        cparts = batch_smooth_parts(cvals, zprod)
        c_sm_batch = sum(1 for d, p in zip(cvals, cparts) if p == abs(d))
        t_batch = time.perf_counter() - t0
        # trial
        t0 = time.perf_counter()
        tres, _ = trial_smooth(cvals, fb)
        c_sm_trial = sum(1 for f in tres if f is not None)
        t_trial = time.perf_counter() - t0
        # per relation
        rb = t_batch / max(1, c_sm_batch)
        rt = t_trial / max(1, c_sm_trial)
        print(f"  {2*bits}b N~2^{log2(N):.0f} B={B} |FB|={len(fb)} cands={len(cands)} sm={c_sm_batch}:")
        print(f"      CFRAC+batch {t_batch:7.3f}s ({c_sm_batch} rel) -> {1000*rb:8.3f} ms/rel")
        print(f"      CFRAC+trial {t_trial:7.3f}s ({c_sm_trial} rel) -> {1000*rt:8.3f} ms/rel "
              f"[batch speedup {rt/rb if rb>0 else float('inf'):.1f}x]")
        flush = sys.stdout.flush(); flush
    print("\nP22 test: does CFRAC+batch cost/relation grow SLOWER than SIQS (escalate) or not (lens holds)?")
