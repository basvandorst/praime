# -*- coding: utf-8 -*-
"""
Systematische zoektocht naar 'eerste gebeurtenis'-regels voor n = p*q (p<q oneven priem), doel f = (p+q)/2.

Idee: een rij v_k (k = start, start+1, ...) die alleen uit n wordt gebouwd, plus een stopgebeurtenis.
De stopindex K(n) wordt voor alle 587 oneven semipriemen n <= 3000 bepaald, daarna wordt gezocht naar een
exacte affiene relatie   delta*K = alpha*p + beta*q + gamma   (kleine gehele alpha, beta, gamma; delta in {1,2,4}).
  alpha == beta  -> K is affien in f;   alpha != beta -> p en q volgen uit n en K via een vierkantsvergelijking.
Alleen 587/587 telt als 'exact'; de rest wordt als bijna-treffer / niets gerapporteerd.

Gebruik:  python3 -I agent_events.py  [--quick]     (schrijft results/agent_events.txt)
Puur stdlib.
"""
import sys, math, random, time
from math import isqrt, gcd
from collections import Counter

HERE = '/home/bas/getalregel'
OUT = HERE + '/results/agent_events.txt'
QUICK = '--quick' in sys.argv

def primes(N):
    s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
    for i in range(2, isqrt(N) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(N + 1) if s[i]]

def semiprimes(N):
    P = primes(N); out = []
    for i, p in enumerate(P):
        if p == 2: continue
        for q in P[i+1:]:
            if p * q > N: break
            out.append((p * q, p, q))
    out.sort(); return out

SEMIS = semiprimes(3000)
if QUICK: SEMIS = [t for t in SEMIS if t[0] <= 800]
GIVEN = {15: 4, 21: 5, 39: 8, 55: 8, 57: 11}

def issq(x):
    if x < 0: return False
    r = isqrt(x); return r * r == x

def ceilsqrt(n):
    r = isqrt(n); return r + (r * r < n)

# ----------------------------------------------------------------------------------------------
# Rijen.  Elke rij is (naam, startfunctie(n)->k0, modulusfunctie(n)->M of None, generator(n, k0, cap)->(vals, red))
#   vals[i] = v_{k0+i} (gereduceerd), red[i] = True als er echt gereduceerd is (ruwe term != waarde).
#   Voor rijen zonder modulus (Fermat-achtige, 'rest'-rijen) is red altijd True.
# ----------------------------------------------------------------------------------------------
SEQS = []
def seq(name, start=lambda n: 1, mod=lambda n: n):
    def deco(gen):
        SEQS.append((name, start, mod, gen)); return gen
    return deco

def make_poly(a, b, c, m):
    def gen(n, k0, cap):
        M = m * n; vals = []; red = []
        for k in range(k0, k0 + cap):
            raw = a * k * k + b * k + c; v = raw % M
            vals.append(v); red.append(raw != v)
        return vals, red
    return gen

for m in (1, 2, 4):
    for a in (1, 2):
        for b in range(-3, 4):
            for c in (0, 1):
                if m > 1 and (a != 1 or c != 0): continue
                nm = f"{a if a!=1 else ''}k²{b:+d}k{c:+d} mod {m if m>1 else ''}n".replace('+0k', '').replace('+0', '').replace(' mod n', ' mod n')
                nm = nm.replace('k²+1k', 'k²+k').replace('k²-1k', 'k²-k')
                SEQS.append((nm, (lambda n: 1), (lambda n, m=m: m * n), make_poly(a, b, c, m)))
for a in (1, 2):
    for b in range(-3, 6):
        nm = f"{a if a!=1 else ''}k²{b:+d}k mod n, start 0".replace('+0k', '').replace('+1k', '+k').replace('-1k', '-k')
        SEQS.append((nm, (lambda n: 0), (lambda n: n), make_poly(a, b, 0, 1)))
for d in (1, 2, 3):
    SEQS.append((f"(k+{d})² mod n", lambda n: 1, lambda n: n, make_poly(1, 2 * d, d * d, 1)))
for r in (5, 6, 7, 12, 15):
    SEQS.append((f"k² mod {r}n", lambda n: 1, lambda n, r=r: r * n, make_poly(1, 0, 0, r)))
# kwadraten vanaf ceil(sqrt n) (Fermat-startpunt)
SEQS.append(("k² mod n, start ⌈√n⌉", ceilsqrt, lambda n: n, make_poly(1, 0, 0, 1)))
SEQS.append(("k² mod 4n, start ⌈√(4n)⌉", lambda n: ceilsqrt(4 * n), lambda n: 4 * n, make_poly(1, 0, 0, 4)))

def make_pow(e):
    def gen(n, k0, cap):
        vals = []; red = []
        for k in range(k0, k0 + cap):
            raw = k ** e; v = raw % n; vals.append(v); red.append(raw != v)
        return vals, red
    return gen
for e in (3, 4, 5, 6):
    SEQS.append((f"k^{e} mod n", lambda n: 1, lambda n: n, make_pow(e)))

def make_fn(fn, start=lambda n: 1, mod=lambda n: n, red_always=False):
    def gen(n, k0, cap):
        M = mod(n); vals = []; red = []
        for k in range(k0, k0 + cap):
            raw = fn(k, n)
            if M is None:
                vals.append(raw); red.append(True)
            else:
                v = raw % M; vals.append(v); red.append(raw != v or red_always)
        return vals, red
    return start, mod, gen

def add_fn(name, fn, start=lambda n: 1, mod=lambda n: n, red_always=False):
    s, m, g = make_fn(fn, start, mod, red_always); SEQS.append((name, s, m, g))

add_fn("k(k+1)/2 mod n (driehoeksgetallen), start 0", lambda k, n: k * (k + 1) // 2, start=lambda n: 0)
add_fn("k(k+1)/2 mod n, start 1", lambda k, n: k * (k + 1) // 2)
add_fn("k(k+1)(k+2) mod n", lambda k, n: k * (k + 1) * (k + 2))
add_fn("k(k+1)(k+2)/6 mod n (tetraëdergetallen)", lambda k, n: k * (k + 1) * (k + 2) // 6)
add_fn("k(k+2) mod n", lambda k, n: k * (k + 2))
add_fn("k(k+3) mod n", lambda k, n: k * (k + 3))
add_fn("1²+…+k² mod n", lambda k, n: k * (k + 1) * (2 * k + 1) // 6)
add_fn("(1+…+k)² mod n (som van derdemachten)", lambda k, n: (k * (k + 1) // 2) ** 2)
add_fn("k²+k+1 mod n", lambda k, n: k * k + k + 1)
add_fn("k²-k+1 mod n", lambda k, n: k * k - k + 1)
add_fn("k²+1 mod n (c=1 al via poly; hier met start 0)", lambda k, n: k * k + 1, start=lambda n: 0)
add_fn("k² mod (n-1)", lambda k, n: k * k, mod=lambda n: n - 1)
add_fn("k² mod (n+1)", lambda k, n: k * k, mod=lambda n: n + 1)
add_fn("k² mod 3n", lambda k, n: k * k, mod=lambda n: 3 * n)
add_fn("k² mod 8n", lambda k, n: k * k, mod=lambda n: 8 * n)
add_fn("k² mod 9n", lambda k, n: k * k, mod=lambda n: 9 * n)
add_fn("(2k+1)² mod 8n", lambda k, n: (2 * k + 1) ** 2, mod=lambda n: 8 * n, start=lambda n: 0)
add_fn("k^k mod n", lambda k, n: pow(k, k, n), red_always=True)
add_fn("2^k mod n", lambda k, n: pow(2, k, n), red_always=True)
add_fn("3^k mod n", lambda k, n: pow(3, k, n), red_always=True)
add_fn("2^k + k mod n", lambda k, n: pow(2, k, n) + k, red_always=True)
add_fn("k·2^k mod n", lambda k, n: k * pow(2, k, n), red_always=True)
add_fn("2^k − k² mod n", lambda k, n: pow(2, k, n) - k * k, red_always=True)

def gen_incr(step, init, start=lambda n: 1, mod=lambda n: n):
    """rij met toestand: v_{k} = step(state, k, n) -> (state, raw)."""
    def gen(n, k0, cap):
        M = mod(n); st = init(n); vals = []; red = []
        for k in range(k0, k0 + cap):
            st, raw = step(st, k, n, M)
            v = raw % M; vals.append(v); red.append(True)
        return vals, red
    return start, mod, gen

def add_incr(name, step, init, start=lambda n: 1, mod=lambda n: n):
    s, m, g = gen_incr(step, init, start, mod); SEQS.append((name, s, m, g))

add_incr("k! mod n", lambda st, k, n, M: ((st * k) % M, (st * k) % M), lambda n: 1)
add_incr("kgv(1..k) mod n", lambda st, k, n, M: (st * k // gcd(st, k), st * k // gcd(st, k)), lambda n: 1)
def step_c2k(st, k, n, M):  # st = C(2(k-1),k-1) exact
    c = st * 2 * (2 * k - 1) // k; return c, c
add_incr("C(2k,k) mod n", step_c2k, lambda n: 1)
def step_cnk(st, k, n, M):  # st = C(n,k-1) exact
    c = st * (n - k + 1) // k; return c, c
add_incr("C(n,k) mod n", step_cnk, lambda n: 1)
add_incr("C(n+1,k) mod n", lambda st, k, n, M: (st * (n + 2 - k) // k,) * 2, lambda n: 1)
add_incr("C(n-1,k) mod n", lambda st, k, n, M: (st * (n - k) // k,) * 2, lambda n: 1)
add_incr("Fibonacci F_k mod n", lambda st, k, n, M: ((st[1], (st[0] + st[1]) % M), st[1]), lambda n: (0, 1))
add_incr("Lucas L_k mod n", lambda st, k, n, M: ((st[1], (st[0] + st[1]) % M), st[1]), lambda n: (2, 1))
add_incr("Pell P_k mod n", lambda st, k, n, M: ((st[1], (st[0] + 2 * st[1]) % M), st[1]), lambda n: (0, 1))
add_incr("Fibonacci-achtig vanaf (1, n mod 7)", lambda st, k, n, M: ((st[1], (st[0] + st[1]) % M), st[1]), lambda n: (1, n % 7))
# iteraties x -> g(x) mod n
add_incr("iteratie x→x² mod n vanaf 2", lambda st, k, n, M: ((st * st) % M, st), lambda n: 2)
add_incr("iteratie x→x²+1 mod n vanaf 2 (rho, referentie)", lambda st, k, n, M: ((st * st + 1) % M, st), lambda n: 2)
add_incr("iteratie x→x²−2 mod n vanaf 3", lambda st, k, n, M: ((st * st - 2) % M, st), lambda n: 3)
add_incr("iteratie x→x²−2 mod n vanaf 4", lambda st, k, n, M: ((st * st - 2) % M, st), lambda n: 4)
add_incr("iteratie x→2x mod n vanaf 1", lambda st, k, n, M: ((2 * st) % M, st), lambda n: 1)
add_incr("iteratie x→x·⌈√n⌉ mod n vanaf 1", lambda st, k, n, M: ((st * ceilsqrt(n)) % M, st), lambda n: 1)
add_incr("iteratie x→(x²+x) mod n vanaf 1", lambda st, k, n, M: ((st * st + st) % M, st), lambda n: 1)
add_incr("iteratie x→n mod x (x=0→stop) vanaf ⌈√n⌉", lambda st, k, n, M: ((n % st) if st else 0, st), ceilsqrt)
add_incr("iteratie x→⌊n/x⌋+x mod n vanaf ⌈√n⌉", lambda st, k, n, M: ((n // st + st) % M if st else 0, st), ceilsqrt)
add_incr("iteratie x→(n mod x)+⌊n/x⌋ vanaf ⌈√n⌉", lambda st, k, n, M: ((n % st + n // st) if st else 0, st), ceilsqrt)

# 'rest'-rijen in k (geen modulus; alles telt als gereduceerd)
add_fn("n mod k", lambda k, n: n % k, start=lambda n: 2, mod=lambda n: None)
add_fn("(−n) mod k", lambda k, n: (-n) % k, start=lambda n: 2, mod=lambda n: None)
add_fn("⌊n/k⌋", lambda k, n: n // k, start=lambda n: 1, mod=lambda n: None)
add_fn("⌊n/k⌋ mod k", lambda k, n: (n // k) % k, start=lambda n: 2, mod=lambda n: None)
add_fn("(n mod k) + (n mod (k+1))", lambda k, n: n % k + n % (k + 1), start=lambda n: 2, mod=lambda n: None)
add_fn("k·(n mod k)", lambda k, n: k * (n % k), start=lambda n: 2, mod=lambda n: None)
add_fn("(k² mod n) mod k", lambda k, n: (k * k % n) % k, start=lambda n: 2, mod=lambda n: None)
add_fn("(k² mod n) mod k, start ⌈√n⌉", lambda k, n: (k * k % n) % k, start=ceilsqrt, mod=lambda n: None)
add_fn("(k² mod n) − k", lambda k, n: (k * k % n) - k, start=ceilsqrt, mod=lambda n: None)
add_fn("⌊n/k⌋ − (n mod k)", lambda k, n: n // k - n % k, start=lambda n: 1, mod=lambda n: None)
add_fn("(n mod k) − (n mod (k+1))", lambda k, n: n % k - n % (k + 1), start=lambda n: 1, mod=lambda n: None)
add_fn("⌊n/k⌋ − ⌊n/(k+1)⌋", lambda k, n: n // k - n // (k + 1), start=lambda n: 1, mod=lambda n: None)
add_fn("k − (n mod k)", lambda k, n: k - n % k, start=lambda n: 2, mod=lambda n: None)
add_fn("⌈√n⌉² − n + k(2⌈√n⌉+k) (= (⌈√n⌉+k)²−n)", lambda k, n: (ceilsqrt(n) + k) ** 2 - n, start=lambda n: 0, mod=lambda n: None)
add_fn("⌊n/k⌋·k mod (k+1)", lambda k, n: (n // k * k) % (k + 1), start=lambda n: 1, mod=lambda n: None)
# Fermat-achtige rijen (gebeurtenis 'kwadraat' is hier de interessante)
add_fn("k² − n, start ⌈√n⌉ (Fermat)", lambda k, n: k * k - n, start=ceilsqrt, mod=lambda n: None)
add_fn("n + k²", lambda k, n: n + k * k, start=lambda n: 1, mod=lambda n: None)
add_fn("4n + k²", lambda k, n: 4 * n + k * k, start=lambda n: 1, mod=lambda n: None)
add_fn("3n + k²", lambda k, n: 3 * n + k * k, start=lambda n: 1, mod=lambda n: None)
add_fn("kn + 1", lambda k, n: k * n + 1, start=lambda n: 1, mod=lambda n: None)
add_fn("kn + 4", lambda k, n: k * n + 4, start=lambda n: 1, mod=lambda n: None)
add_fn("kn + k²", lambda k, n: k * n + k * k, start=lambda n: 1, mod=lambda n: None)
add_fn("⌈√(kn)⌉² − kn", lambda k, n: ceilsqrt(k * n) ** 2 - k * n, start=lambda n: 1, mod=lambda n: None)
add_fn("⌈√(4kn)⌉² − 4kn (Lehman-rij)", lambda k, n: ceilsqrt(4 * k * n) ** 2 - 4 * k * n, start=lambda n: 1, mod=lambda n: None)
add_fn("kn − ⌊√(kn)⌋²", lambda k, n: k * n - isqrt(k * n) ** 2, start=lambda n: 1, mod=lambda n: None)
add_fn("⌈√(kn)⌉ mod k", lambda k, n: ceilsqrt(k * n) % k, start=lambda n: 2, mod=lambda n: None)
add_fn("⌊√(kn)⌋ mod k", lambda k, n: isqrt(k * n) % k, start=lambda n: 2, mod=lambda n: None)
add_fn("⌊k·√n⌋ mod k", lambda k, n: isqrt(k * k * n) % k, start=lambda n: 2, mod=lambda n: None)
add_fn("⌊n·k/(k+1)⌋ mod k", lambda k, n: (n * k // (k + 1)) % k, start=lambda n: 2, mod=lambda n: None)

# ----------------------------------------------------------------------------------------------
# Gebeurtenissen: elk geeft de eerste index k (>= k0) waarop de gebeurtenis plaatsvindt, of None.
# ----------------------------------------------------------------------------------------------
def ev_repeat(vals, red, k0, n, M):
    seen = set()
    for i, v in enumerate(vals):
        if v in seen: return k0 + i
        seen.add(v)
def ev_zero(vals, red, k0, n, M):
    for i, v in enumerate(vals):
        if v == 0 and (red[i] or k0 + i > k0): return k0 + i
def ev_square(vals, red, k0, n, M):          # eerste waarde die een kwadraat is nadat er gereduceerd is
    for i, v in enumerate(vals):
        if red[i] and v >= 0 and issq(v): return k0 + i
def ev_square_nz(vals, red, k0, n, M):       # idem, maar waarde > 0
    for i, v in enumerate(vals):
        if red[i] and v > 0 and issq(v): return k0 + i
def ev_ltk(vals, red, k0, n, M):             # eerste waarde < k (na reductie)
    for i, v in enumerate(vals):
        if red[i] and v < k0 + i: return k0 + i
def ev_ltsqrt(vals, red, k0, n, M):          # eerste waarde < sqrt(n) (na reductie)
    s = isqrt(n)
    for i, v in enumerate(vals):
        if red[i] and 0 <= v < s: return k0 + i
def ev_neg(vals, red, k0, n, M):             # eerste waarde gelijk aan min een eerdere waarde (mod M)
    if M is None: return None
    seen = set()
    for i, v in enumerate(vals):
        if v and (M - v) % M in seen: return k0 + i
        seen.add(v)
def ev_consec(vals, red, k0, n, M):
    for i in range(1, len(vals)):
        if vals[i] == vals[i-1]: return k0 + i
def ev_gcd(vals, red, k0, n, M):
    for i, v in enumerate(vals):
        g = gcd(v, n)
        if 1 < g < n: return k0 + i
def ev_index(vals, red, k0, n, M):           # waarde gelijk aan een eerdere index
    for i, v in enumerate(vals):
        if k0 <= v < k0 + i: return k0 + i
def ev_fixed(vals, red, k0, n, M):           # waarde gelijk aan huidige index (k > k0)
    for i, v in enumerate(vals):
        if i > 0 and v == k0 + i: return k0 + i
def ev_one(vals, red, k0, n, M):
    for i, v in enumerate(vals):
        if i > 1 and v == 1: return k0 + i
def ev_decr(vals, red, k0, n, M):
    for i in range(1, len(vals)):
        if vals[i] < vals[i-1]: return k0 + i
def ev_divk(vals, red, k0, n, M):            # k deelt de waarde (waarde != 0, k >= 2, na reductie)
    for i, v in enumerate(vals):
        k = k0 + i
        if k >= 2 and red[i] and v != 0 and v % k == 0: return k
def ev_prevsq(vals, red, k0, n, M):          # waarde = j² voor een eerdere index j (j < k)
    for i, v in enumerate(vals):
        if v >= 0:
            r = isqrt(v)
            if r * r == v and k0 <= r < k0 + i: return k0 + i
def ev_nonzero(vals, red, k0, n, M):         # eerste waarde != 0 (voor C(n,k)-achtige rijen)
    for i, v in enumerate(vals):
        if v != 0 and i > 0: return k0 + i

EVENTS = [("herhaling", ev_repeat), ("nul", ev_zero), ("kwadraat", ev_square), ("kwadraat>0", ev_square_nz),
          ("waarde<k", ev_ltk), ("waarde<√n", ev_ltsqrt), ("−eerdere", ev_neg), ("twee gelijk", ev_consec),
          ("1<ggd<n", ev_gcd), ("=eerdere index", ev_index), ("=index", ev_fixed), ("=1", ev_one),
          ("daling", ev_decr), ("k|waarde", ev_divk), ("=j² eerder", ev_prevsq), ("≠0", ev_nonzero)]

# ----------------------------------------------------------------------------------------------
# Affiene passing  delta*K = alpha*p + beta*q + gamma
# ----------------------------------------------------------------------------------------------
GRID = [(a, b, d) for d in (1, 2, 4) for a in range(-8, 9) for b in range(-8, 9) if (a, b) != (0, 0)]  # constante K is triviaal
def best_fit(Ks):
    """Ks: lijst (n,p,q,K). Geeft (hits, alpha, beta, gamma, delta, missers)."""
    data = [(p, q, K) for n, p, q, K in Ks if K is not None]
    best = (0, 0, 0, 0, 1)
    if not data: return best + ([],)
    for a, b, d in GRID:
        cnt = Counter(d * K - a * p - b * q for p, q, K in data)
        g, h = cnt.most_common(1)[0]
        if h > best[0] or (h == best[0] and (abs(a) + abs(b) + abs(g) + d) < (abs(best[1]) + abs(best[2]) + abs(best[3]) + best[4])):
            best = (h, a, b, g, d)
    h, a, b, g, d = best
    missers = [(n, p, q, K) for n, p, q, K in Ks if K is None or d * K != a * p + b * q + g]
    return h, a, b, g, d, missers

def fmt_fit(a, b, g, d):
    if a == b:
        s = f"{2*a}f" if a else ""
        return (f"K = ({s}{g:+d})/{d}" if d > 1 else f"K = {s}{g:+d}").replace("+0", "").replace("K = /", "K = 0/")
    return f"{d if d>1 else ''}K = {a}p {b:+d}q {g:+d}".replace("+0", "").replace(" 1p", " p")

def run_search(log):
    t0 = time.time()
    results = []
    log(f"{len(SEMIS)} oneven semipriemen p<q, n <= {SEMIS[-1][0]};  {len(SEQS)} rijen x {len(EVENTS)} gebeurtenissen\n")
    for sname, start, mod, gen in SEQS:
        ts = time.time()
        per_event = {en: [] for en, _ in EVENTS}
        for n, p, q in SEMIS:
            k0 = start(n); M = mod(n); cap = n + 2
            try:
                vals, red = gen(n, k0, cap)
            except Exception as e:
                vals, red = [], []
            for en, ef in EVENTS:
                try: K = ef(vals, red, k0, n, M)
                except Exception: K = None
                per_event[en].append((n, p, q, K))
        for en, _ in EVENTS:
            Ks = per_event[en]
            none = sum(1 for t in Ks if t[3] is None)
            h, a, b, g, d, miss = best_fit(Ks)
            results.append((h, sname, en, a, b, g, d, none, miss, Ks))
        log(f"  [{time.time()-ts:5.1f}s] {sname}")
    results.sort(key=lambda r: -r[0])
    return results, time.time() - t0

# ----------------------------------------------------------------------------------------------
# Controle op grote semipriemen
# ----------------------------------------------------------------------------------------------
_PODD = None
def rand_semis(count, seed=12345):
    global _PODD
    if _PODD is None: _PODD = [x for x in primes(100000) if x > 2]
    rnd = random.Random(seed); Podd = _PODD
    out = []
    while len(out) < count:
        p = rnd.choice(Podd[:200]) if rnd.random() < 0.5 else rnd.choice(Podd)   # helft met kleine p
        q = rnd.choice(Podd)
        if p == q: continue
        p, q = min(p, q), max(p, q)
        out.append((p * q, p, q))
    return out

HEAVY = ("kgv", "C(2k,k)", "C(n,k)", "C(n+1,k)", "C(n-1,k)")   # exacte grote gehele getallen: kleinere stapgrens
def verify_large(sname, start, mod, gen, ef, a, b, g, d, log, cap_steps=400000):
    ok = 0; tested = 0; fails = []
    if sname.startswith(HEAVY): cap_steps = 20000
    t0 = time.time()
    for n, p, q in rand_semis(30):
        if time.time() - t0 > 90: fails.append(('tijdslimiet',)); break
        if (a * p + b * q + g) % d: fails.append((n, 'niet-geheel')); continue
        K = (a * p + b * q + g) // d
        k0 = start(n)
        if K < k0 or K - k0 + 3 > cap_steps: continue
        tested += 1
        try:
            vals, red = gen(n, k0, K - k0 + 3)
            Kf = ef(vals, red, k0, n, mod(n))
        except Exception as e:
            Kf = ('fout', str(e)[:40])
        if Kf == K: ok += 1
        else: fails.append((n, p, q, K, Kf))
    return ok, tested, fails

# ----------------------------------------------------------------------------------------------
# Gerichte experimenten
# ----------------------------------------------------------------------------------------------
def exp_lehman(log):
    """Eén rij over r: s_r = ⌈√(4rn)⌉² − 4rn; stop bij het eerste kwadraat. Dan (k−b)(k+b) = 4rn, ggd(k−b, n) geeft een factor.
    Varianten: venster w (ook ⌈√(4rn)⌉+1, …, +w−1 testen) en eerst proefdelingen t/m n^(1/3)."""
    log("\n== Experiment L: Lehman als één rij (eerste r met ⌈√(4rn)⌉²−4rn een kwadraat) ==")
    def first_r(n, w, trial):
        steps = 0; rmax = 4 * n if n < 10**5 else 50 * round(n ** (1 / 3)) + 1000
        if trial:
            B = round(n ** (1 / 3)) + 1
            for dd in range(3, B + 1, 2):
                steps += 1
                if n % dd == 0: return steps, ('deler', dd)
        r = 0
        while True:
            r += 1
            k = ceilsqrt(4 * r * n)
            for j in range(w):
                steps += 1
                s = (k + j) ** 2 - 4 * r * n
                if issq(s):
                    bb = isqrt(s); gg = gcd(k + j - bb, n)
                    if 1 < gg < n: return steps, ('r', r, k + j, bb, gg)
                    # triviale ontbinding (k−b = 1 of k−b = 4r ...): doorgaan
            if r > rmax: return steps, None
    for w, trial in ((1, False), (2, False), (3, False), (1, True), (2, True)):
        worst = []; tot = 0; okc = 0
        for n, p, q in SEMIS:
            st, res = first_r(n, w, trial)
            if res is None: continue
            okc += 1; tot += st; worst.append((st / n ** (1 / 3), n, p, q, st, res))
        worst.sort(reverse=True)
        log(f"  venster w={w}, proefdeling t/m n^(1/3): {trial}  — gevonden {okc}/{len(SEMIS)}, gemiddeld {tot/okc:.1f} stappen, "
            f"max stappen/n^(1/3) = {worst[0][0]:.2f} bij n={worst[0][1]}={worst[0][2]}·{worst[0][3]} ({worst[0][4]} stappen)")
        log("    slechtste 5: " + ", ".join(f"n={w_[1]}:{w_[4]}st(r~{w_[5][1] if w_[5][0]=='r' else 'deler'})" for w_ in worst[:5]))
    # worst case over een grotere steekproef p,q in [10^4, 10^5]
    rnd = random.Random(99); P = [x for x in primes(100000) if x > 10000]
    for w in (1, 2):
        worst = (0, None); tot = 0; cnt = 0; fail = 0
        for _ in range(300 if not QUICK else 40):
            p, q = sorted(rnd.sample(P, 2)); n = p * q
            st, res = first_r(n, w, True)
            if res is None: fail += 1; continue
            cnt += 1; tot += st; ratio = st / n ** (1 / 3)
            if ratio > worst[0]: worst = (ratio, (n, p, q, st, res[0], res[1]))
        log(f"  Steekproef {cnt} semipriemen met p,q in [10^4,10^5], w={w}, proefdeling: gemiddeld {tot/max(cnt,1):.0f} stappen = "
            f"{tot/max(cnt,1)/ (10**9)**(1/3):.2f}·n^(1/3) (grof), slechtste stappen/n^(1/3) = {worst[0]:.2f} bij {worst[1]}; geen r gevonden: {fail}")
    # grotere n
    log("  Grote n (w=1, met proefdeling): stappen vs n^(1/3) en vs Fermat f−⌈√n⌉")
    for n, p, q in rand_semis(12, seed=7):
        st, res = first_r(n, 1, True)
        log(f"    n={n} = {p}·{q}: {st} stappen (n^(1/3)={n**(1/3):.0f}, Fermat zou {(p+q)//2-ceilsqrt(n)} stappen kosten) via {res[0]}")

def exp_divk(log):
    log("\n== Experiment D: eerste k ≥ ⌈√n⌉ waarvoor k | (k² mod n) ==")
    ok = 0; miss = []
    for n, p, q in SEMIS:
        k = ceilsqrt(n)
        while True:
            v = k * k % n
            if v % k == 0: break
            k += 1
        if k == q: ok += 1
        elif len(miss) < 5: miss.append((n, p, q, k))
    log(f"  K = q: {ok}/{len(SEMIS)}  missers {miss}")

def exp_binom(log):
    log("\n== Experiment B: eerste k ≥ 1 met C(n,k) niet deelbaar door n ==")
    ok = 0; miss = []
    for n, p, q in SEMIS:
        c = 1; k = 0
        while True:
            k += 1; c = c * (n - k + 1) // k
            if c % n: break
        if k == p: ok += 1
        elif len(miss) < 5: miss.append((n, p, q, k))
    log(f"  K = p: {ok}/{len(SEMIS)}  missers {miss}")

def exp_triangular(log):
    log("\n== Experiment T: driehoeksgetallen T_k = k(k+1)/2 mod n (start k=0), eerste herhaling ==")
    ok = 0; miss = []; recon = 0
    for n, p, q in SEMIS:
        seen = set(); K = None
        for k in range(0, n + 2):
            v = k * (k + 1) // 2 % n
            if v in seen: K = k; break
            seen.add(v)
        if 2 * K == 2 * p + q - 1: ok += 1
        elif len(miss) < 5: miss.append((n, p, q, K))
        # reconstructie: 2x² − (2K+1)x + n = 0
        S = 2 * K + 1; D = S * S - 8 * n     # {2p, q} = wortels van x² − S x + 2n = 0
        if D >= 0 and issq(D):
            r1, r2 = (S - isqrt(D)) // 2, (S + isqrt(D)) // 2
            if {r1, r2} == {2 * p, q}: recon += 1
    log(f"  K = (2p+q−1)/2 = f + (p−1)/2: {ok}/{len(SEMIS)}  missers {miss};  {{2p,q}} als wortels van x²−(2K+1)x+2n=0: {recon}/{len(SEMIS)}")
    for n in GIVEN:
        seen = set(); seqv = []
        for k in range(0, n + 2):
            v = k * (k + 1) // 2 % n; seqv.append(v)
            if v in seen: break
            seen.add(v)
        log(f"    {n}: {seqv} -> K={len(seqv)-1}")

def exp_k2b(log):
    log("\n== Experiment Q: k² + b·k mod n (start k=0), eerste herhaling, index als functie van p,q ==")
    for b in range(-3, 6):
        cnt = Counter()
        for n, p, q in SEMIS:
            seen = set(); K = None
            for k in range(0, n + 2):
                v = (k * k + b * k) % n
                if v in seen: K = k; break
                seen.add(v)
            f = (p + q) // 2
            if b % 2 == 0: cnt[('f%+d' % (K - f))] += 1
            else: cnt[('f+(p-1)/2%+d' % (K - f - (p - 1) // 2))] += 1
        log(f"  b={b:+d}: " + ", ".join(f"{k}: {v}" for k, v in cnt.most_common(4)))

def main():
    lines = []
    def log(s=''):
        print(s); lines.append(s)
    log(f"agent_events.py — {time.strftime('%Y-%m-%d %H:%M')}  (quick={QUICK})")
    results, dt = run_search(log)
    log(f"\nzoektijd {dt:.0f}s\n")
    N = len(SEMIS)
    log("== EXACT (587/587) ==")
    exact = [r for r in results if r[0] == N]
    for h, sname, en, a, b, g, d, none, miss, Ks in exact:
        ex = {n: K for n, p, q, K in Ks if n in GIVEN}
        log(f"  {sname:48s} | {en:14s} | {fmt_fit(a,b,g,d):26s} | 15,21,39,55,57 -> {[ex[n] for n in GIVEN]}")
    log(f"\n== BIJNA (>= {int(0.9*N)}/{N}) ==")
    for h, sname, en, a, b, g, d, none, miss, Ks in results:
        if 0.9 * N <= h < N:
            log(f"  {h}/{N} {sname:46s} | {en:14s} | {fmt_fit(a,b,g,d):26s} | geen gebeurtenis: {none} | missers: {miss[:4]}")
    log(f"\n== REST (beste passing per rij/gebeurtenis, < 90%) ==")
    for h, sname, en, a, b, g, d, none, miss, Ks in results:
        if h < 0.9 * N:
            log(f"  {h:3d}/{N} {sname:46s} | {en:14s} | {fmt_fit(a,b,g,d):26s} | geen gebeurtenis: {none}")
    # grote controle voor exacte regels
    log("\n== Controle exacte regels op 30 willekeurige semipriemen (p,q < 10^5) ==")
    seqmap = {s[0]: s for s in SEQS}; evmap = dict(EVENTS)
    for h, sname, en, a, b, g, d, none, miss, Ks in exact:
        _, start, mod, gen = seqmap[sname]
        ok, tested, fails = verify_large(sname, start, mod, gen, evmap[en], a, b, g, d, log)
        log(f"  {sname:48s} | {en:14s} | {fmt_fit(a,b,g,d):26s} | groot: {ok}/{tested}" + (f" missers {fails[:3]}" if fails else ""))
    exp_triangular(log); exp_k2b(log); exp_divk(log); exp_binom(log); exp_lehman(log)
    with open(OUT, 'w') as fh: fh.write("\n".join(lines) + "\n")
    print("\n->", OUT)

if __name__ == '__main__':
    main()
