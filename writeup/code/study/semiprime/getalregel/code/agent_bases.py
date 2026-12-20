#!/usr/bin/env python3 -I
"""
agent_bases.py -- systematische zoektocht naar exacte identiteiten van het type
   "aggregaat over alle grondtallen b van een eenvoudige cijfer-/reststatistiek van n"
die p+q (of p, q apart) opleveren voor oneven semipriemen n = p*q, p<q.

Alleen stdlib. Draaien met:  python3 -I agent_bases.py  [--fast-only]
Uitvoer: ../results/agent_bases.txt
"""
import sys, os, math, random, time
from fractions import Fraction
from math import isqrt, gcd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'results', 'agent_bases.txt')
out_lines = []
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s); out_lines.append(s)

# ---------------------------------------------------------------- getaltheorie
def primes(N):
    s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
    for i in range(2, isqrt(N) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(N + 1) if s[i]]

def factor(m):
    f = {}; d = 2
    while d * d <= m:
        while m % d == 0: f[d] = f.get(d, 0) + 1; m //= d
        d += 1
    if m > 1: f[m] = f.get(m, 0) + 1
    return f

def divisors(m):
    ds = [1]
    for p, e in factor(m).items():
        ds = [d * p**k for d in ds for k in range(e + 1)]
    return sorted(ds)

def sigma(m): return sum(divisors(m))
def tau(m): return len(divisors(m))
def v(b, m):
    k = 0
    while m % b == 0: m //= b; k += 1
    return k
def Cfun(m):   # sum_{b>=2} v_b(m)  = aantal paren (b,j), j>=1, b^j | m
    return sum(v(b, m) for b in divisors(m) if b >= 2)
def Tfun(m):   # sum_{b>=2} (b-1) v_b(m)
    return sum((b - 1) * v(b, m) for b in divisors(m) if b >= 2)

# ---------------------------------------------------------------- cijferstatistieken
def digits(m, b):
    """cijfers van m in basis b, minst significante eerst (m>=0)."""
    if m == 0: return [0]
    d = []
    while m: m, r = divmod(m, b); d.append(r)
    return d

STAT_NAMES = [
 'cijfersom', 'aantal_cijfers', 'leidend_cijfer', 'laatste_cijfer', 'aantal_nullen',
 'aantal_verschillende', 'cijferproduct', 'product_nietnul', 'digitale_wortel',
 'alternerende_som', 'som_kwadraten', 'carries_m_plus_m', 'carries_m_plus_1',
 'trailing_zeros', 'cijfersom_2m', 'cijfersom_m2', 'cijfersom_m_min_1',
 'max_cijfer', 'min_cijfer', 'aantal_bmin1', 'positiegewogen_som', 'aantal_enen',
 'pariteit_cijfersom', 'is_palindroom', 'is_repdigit', 'tweede_cijfer', 'laatste_twee',
 'eindigt_op_nul', 'cijfersom_min_cijfersom_mmin1', 'kwadraat_cijfersomverschil',
]

def stats_for(m, b):
    d = digits(m, b)
    L = len(d)
    s = sum(d)
    # carries bij m+m
    c = 0; carry = 0
    for x in d:
        t = 2 * x + carry
        carry = 1 if t >= b else 0
        c += carry
    # carries bij m+1 = aantal eind-(b-1)'s
    c1 = 0
    for x in d:
        if x == b - 1: c1 += 1
        else: break
    tz = 0
    for x in d:
        if x == 0: tz += 1
        else: break
    prod = 1
    for x in d: prod *= x
    pnz = 1
    for x in d:
        if x: pnz *= x
    alt = sum(x if j % 2 == 0 else -x for j, x in enumerate(d))
    dm1 = digits(m - 1, b); sm1 = sum(dm1)
    return [
        s, L, d[-1], d[0], d.count(0),
        len(set(d)), prod, pnz, (1 + (m - 1) % (b - 1)) if b > 2 else 1,
        alt, sum(x * x for x in d), c, c1,
        tz, sum(digits(2 * m, b)), sum(digits(m * m, b)), sm1,
        max(d), min(d), d.count(b - 1), sum((j + 1) * x for j, x in enumerate(d)), d.count(1),
        s & 1, int(d == d[::-1]), int(len(set(d)) == 1), (m // b) % b, m % (b * b),
        int(d[0] == 0), s - sm1, (s - sm1) ** 2,
    ]

NS = len(STAT_NAMES)
WEIGHTS = ['1', 'b', 'b2']        # gewichten w(b) = 1, b, b^2
RANGES = ['klein', 'groot']       # b <= isqrt(m)  /  isqrt(m) < b <= m   ('alles' = som)

def aggregates(m):
    """dict (stat, gewicht, bereik) -> som over b=2..m van w(b)*stat_b(m)."""
    r = isqrt(m)
    acc = [[[0] * NS for _ in WEIGHTS] for _ in RANGES]
    for b in range(2, m + 1):
        st = stats_for(m, b)
        rg = 0 if b <= r else 1
        a1, ab, ab2 = acc[rg]
        b2 = b * b
        for i in range(NS):
            x = st[i]
            if x:
                a1[i] += x; ab[i] += b * x; ab2[i] += b2 * x
    return acc

# ---------------------------------------------------------------- exacte lineaire algebra
def solve_exact(cols, y):
    """Zoek coefficienten c (Fractions) met sum_j c_j cols[j][i] == y[i] voor alle i.
    Return (c, None) bij exacte fit, (None, reden) anders. cols: lijst van lijsten (alle lengte N)."""
    k = len(cols); N = len(y)
    # Gauss-eliminatie op de getransponeerde: zoek k onafhankelijke rijen
    rows = []  # (pivotkolom, rijvector over k+1 kolommen)
    piv = []
    for i in range(N):
        vec = [Fraction(cols[j][i]) for j in range(k)] + [Fraction(y[i])]
        for pc, pr in rows:
            if vec[pc]:
                f = vec[pc] / pr[pc]
                vec = [a - f * c for a, c in zip(vec, pr)]
        pc = next((j for j in range(k) if vec[j]), None)
        if pc is None:
            if vec[k]: return None, 'inconsistent'
            continue
        rows.append((pc, vec)); piv.append(i)
        if len(rows) == k: break
    if len(rows) < k:
        # kolommen afhankelijk; los op in de deelruimte: zet vrije coefficienten op 0
        pass
    # terugsubstitutie
    c = [Fraction(0)] * k
    for pc, vec in reversed(rows):
        s = vec[k] - sum(vec[j] * c[j] for j in range(k) if j != pc)
        c[pc] = s / vec[pc]
    # verifieer alles
    for i in range(N):
        if sum(c[j] * cols[j][i] for j in range(k)) != y[i]:
            return None, 'inconsistent'
    return c, None

def fmt_coef(c):
    if c.denominator == 1: return str(c.numerator)
    return f'{c.numerator}/{c.denominator}'

def fmt_lin(coefs, names):
    parts = []
    for c, nm in zip(coefs, names):
        if c == 0: continue
        if nm == '1': parts.append(fmt_coef(c))
        elif c == 1: parts.append(nm)
        elif c == -1: parts.append('-' + nm)
        else: parts.append(f'{fmt_coef(c)}*{nm}')
    s = ' + '.join(parts).replace('+ -', '- ')
    return s if s else '0'

# ---------------------------------------------------------------- data
def semiprimes_upto(N):
    ps = primes(N // 3 + 1)
    out = []
    for i, p in enumerate(ps):
        if p == 2: continue
        for q in ps[i + 1:]:
            if p * q > N: break
            out.append((p * q, p, q))
    return sorted(out)

def random_semiprimes(k, lo_p, hi_p, nmin, nmax, seed):
    rng = random.Random(seed)
    ps = [p for p in primes(hi_p) if p >= lo_p and p % 2]
    out = set()
    while len(out) < k:
        p, q = rng.sample(ps, 2)
        if p > q: p, q = q, p
        if nmin <= p * q <= nmax: out.add((p * q, p, q))
    return sorted(out)

# ---------------------------------------------------------------- snelle paden (alleen cijfersom-achtig, O(m))
def fast_sums(m):
    """Geeft voor m: sommen over b=2..m van  s_b(m), alt_b(m), b*s_b(m), (b-1)*tz_b(m), b*[b|m],
    gesplitst klein/groot. Gebruikt dat m voor b>isqrt(m) precies twee cijfers heeft."""
    r = isqrt(m)
    S1 = [0, 0]; SA = [0, 0]; SB = [0, 0]; TZ = [0, 0]; BD = [0, 0]
    for b in range(2, r + 1):
        d = digits(m, b); s = sum(d)
        alt = sum(x if j % 2 == 0 else -x for j, x in enumerate(d))
        S1[0] += s; SA[0] += alt; SB[0] += b * s
        tz = 0
        for x in d:
            if x == 0: tz += 1
            else: break
        TZ[0] += (b - 1) * tz
        if m % b == 0: BD[0] += b
    for b in range(r + 1, m + 1):
        q, rr = divmod(m, b)       # m = q*b + rr, q < b (want b > sqrt m) -> cijfers (q, rr)
        s = q + rr
        S1[1] += s; SA[1] += rr - q; SB[1] += b * s
        if rr == 0:
            TZ[1] += (b - 1); BD[1] += b
    return dict(S1=S1, SA=SA, SB=SB, TZ=TZ, BD=BD)

def fast_checks(cases, label):
    """Verifieer de bewezen identiteiten op (n,p,q)-lijst met het snelle pad."""
    P(f'\n== Snelle verificatie van de bewezen identiteiten op {len(cases)} semipriemen ({label}) ==')
    ok = {k: 0 for k in ['K1 cijfersom', 'K2 alternerend', 'K3 gewicht b -> p2+q2', 'K4 split p', 'K4 split q',
                         'K5 trailing zeros (b-1)', 'K6 som grondtallen eindigend op 0', 'K7 2n-versie']}
    t0 = time.time(); k7 = 0
    for n, p, q in cases:
        S = p + q
        fn = fast_sums(n); fm = fast_sums(n - 1)
        An = sum(fn['S1']); Am = sum(fm['S1'])
        if An - Am == n + 1 - S: ok['K1 cijfersom'] += 1
        if sum(fn['SA']) - sum(fm['SA']) == n - 5 - S: ok['K2 alternerend'] += 1
        Bn = sum(fn['SB']); Bm = sum(fm['SB'])
        # sum_{b=2}^{n} b - (p^2-p) - (q^2-q)
        if Bn - Bm == n * (n + 1) // 2 - 1 - (p * p + q * q) + S: ok['K3 gewicht b -> p2+q2'] += 1
        # split: let op isqrt(n) == isqrt(n-1) voor niet-kwadraten
        if fn['S1'][0] - fm['S1'][0] == isqrt(n) - p: ok['K4 split p'] += 1
        if fn['S1'][1] - fm['S1'][1] == n + 1 - isqrt(n) - q: ok['K4 split q'] += 1
        if sum(fn['TZ']) == n + S - 3: ok['K5 trailing zeros (b-1)'] += 1
        if sum(fn['BD']) == n + S: ok['K6 som grondtallen eindigend op 0'] += 1
        if n <= 2_000_000:
            k7 += 1
            f2 = fast_sums(2 * n); f2m = fast_sums(2 * n - 1)
            if sum(f2['S1']) - sum(f2m['S1']) == n + 3 - 3 * S: ok['K7 2n-versie'] += 1
    for k, c in ok.items():
        tot = k7 if k.startswith('K7') else len(cases)
        P(f'  {k:40s} {c}/{tot}' + ('  (alleen n <= 2e6 getest)' if k.startswith('K7') else ''))
    P(f'  ({time.time()-t0:.1f}s)  n-waarden: {[c[0] for c in cases]}')

# ---------------------------------------------------------------- hoofdprogramma
def main():
    fast_only = '--fast-only' in sys.argv
    P('agent_bases.py --', time.strftime('%Y-%m-%d %H:%M'))
    train = semiprimes_upto(2000)
    hold = random_semiprimes(30, 3, 400, 5000, 40000, seed=20261206)
    P(f'training: {len(train)} oneven semipriemen n<=2000; hold-out: {len(hold)} willekeurige semipriemen 5000<=n<=40000')
    P('hold-out:', [h[0] for h in hold])

    if not fast_only:
        feature_search(train, hold)
        extra_checks(train)

    # grote hold-out voor de bewezen identiteiten
    big = random_semiprimes(30, 100, 3000, 10**5, 9 * 10**6, seed=7)
    fast_checks(train[:60] + hold, 'training-deel + hold-out')
    fast_checks(big, 'p,q <= 3000, n tot 9e6')

    with open(OUT, 'w') as f: f.write('\n'.join(out_lines) + '\n')
    print('geschreven:', OUT)

def feature_search(train, hold):
    cases = train + hold
    N = len(cases)
    t0 = time.time()
    # aggregaten voor m in {n-1, n, n+1, 2n}
    AG = {}
    for idx, (n, p, q) in enumerate(cases):
        for m in (n - 1, n, n + 1, 2 * n):
            if m not in AG: AG[m] = aggregates(m)
        if idx % 50 == 0: print(f'  ... {idx}/{N} ({time.time()-t0:.0f}s)', file=sys.stderr)
    P(f'feature-tabel berekend in {time.time()-t0:.0f}s')

    # feature-vectoren
    COMBOS = {'F(n)': lambda n: [(1, n)], 'F(n)-F(n-1)': lambda n: [(1, n), (-1, n - 1)],
              'F(n+1)-F(n)': lambda n: [(1, n + 1), (-1, n)], 'F(2n)-2F(n)': lambda n: [(1, 2 * n), (-2, n)]}
    feats = {}  # naam -> lijst van N ints
    for ci, cname in enumerate(COMBOS):
        for si, sname in enumerate(STAT_NAMES):
            for wi, wname in enumerate(WEIGHTS):
                for rname in RANGES + ['alles']:
                    vec = []
                    for n, p, q in cases:
                        tot = 0
                        for coef, m in COMBOS[cname](n):
                            acc = AG[m]
                            if rname == 'alles': val = acc[0][wi][si] + acc[1][wi][si]
                            else: val = acc[RANGES.index(rname)][wi][si]
                            tot += coef * val
                        vec.append(tot)
                    feats[f'{cname}[{sname}, w={wname}, {rname}]'] = vec
    # dedupliceer identieke vectoren
    seen = {}
    for k, vec in feats.items():
        key = tuple(vec)
        seen.setdefault(key, []).append(k)
    P(f'{len(feats)} features, {len(seen)} verschillende waardenvectoren')

    # basis voor verklaring
    def basis_for(n, p, q):
        return {
            '1': 1, 'n': n, 'n^2': n * n, 'isqrt(n)': isqrt(n), 'p': p, 'q': q, 'p^2': p * p, 'q^2': q * q,
            '[p|q-1]': int((q - 1) % p == 0),
            'd(n-1)': tau(n - 1), 'sigma(n-1)': sigma(n - 1), 'C(n-1)': Cfun(n - 1), 'T(n-1)': Tfun(n - 1),
            'd(n+1)': tau(n + 1), 'sigma(n+1)': sigma(n + 1), 'C(n+1)': Cfun(n + 1), 'T(n+1)': Tfun(n + 1),
            'd(2n-1)': tau(2 * n - 1), 'sigma(2n-1)': sigma(2 * n - 1),
            'd(2n+1)': tau(2 * n + 1), 'sigma(2n+1)': sigma(2 * n + 1), 'T(2n+1)': Tfun(2 * n + 1),
        }
    B = [basis_for(*c) for c in cases]
    bnames = list(B[0].keys())
    bcols = [[row[nm] for row in B] for nm in bnames]
    core = ['1', 'n', 'n^2', 'isqrt(n)', 'p', 'q', 'p^2', 'q^2']
    core_cols = [bcols[bnames.index(nm)] for nm in core]

    P('\n== Verklaring van elke feature in de basis {1, n, isqrt(n), p, q, p^2, q^2, [p|q-1], d/sigma/C/T van n-1, n+1, 2n-1, 2n+1} ==')
    P('   (C(m) = som_{b>=2} v_b(m), T(m) = som_{b>=2} (b-1) v_b(m); voor kwadraatvrij m: C = d(m)-1, T = sigma(m)-d(m))')
    explained_core = []; explained_nb = []; unexplained = []
    for key, names in seen.items():
        vec = list(key)
        c, err = solve_exact(core_cols, vec)
        if c is not None:
            explained_core.append((names, fmt_lin(c, core), c)); continue
        c, err = solve_exact(bcols, vec)
        if c is not None: explained_nb.append((names, fmt_lin(c, bnames)))
        else: unexplained.append(names)
    P(f'\n-- {len(explained_core)} waardenvectoren liggen in de kern-basis {{1,n,isqrt,p,q,p^2,q^2}} --')
    informative = []
    for names, s, c in sorted(explained_core, key=lambda t: t[0][0]):
        has_pq = any(c[i] != 0 for i in range(4, 8))
        tag = ' <== bevat p/q-informatie' if has_pq else ''
        if has_pq: informative.append((names, s, c))
        P(f'  {" = ".join(names[:3])}{" (+%d)" % (len(names)-3) if len(names) > 3 else ""}\n      = {s}{tag}')
    P(f'\n-- {len(explained_nb)} waardenvectoren hebben buur-termen nodig (d/sigma/C/T van n-1, n+1, 2n+-1 of [p|q-1]) --')
    for names, s in sorted(explained_nb, key=lambda t: t[0][0]):
        P(f'  {" = ".join(names[:3])}{" (+%d)" % (len(names)-3) if len(names) > 3 else ""}\n      = {s}')
    P(f'\n-- {len(unexplained)} waardenvectoren NIET verklaard door de basis --')
    from collections import Counter
    cnt = Counter()
    for names in unexplained:
        for nm in names:
            combo = nm.split('[')[0]; stat = nm.split('[')[1].split(',')[0]
            cnt[(combo, stat)] += 1
    P('  samenvatting (combinatie, statistiek) -> aantal onverklaarde features (max 9 per cel: 3 gewichten x 3 bereiken):')
    for (combo, stat), c in sorted(cnt.items()):
        P(f'    {combo:14s} {stat:32s} {c}')
    P('  volledige lijst:')
    for names in sorted(unexplained, key=lambda t: t[0]):
        P(f'  {" = ".join(names[:4])}{" (+%d)" % (len(names)-4) if len(names) > 4 else ""}')

    # doelgerichte fits: doel = a*g + b + c*n + d*isqrt(n)
    P('\n== Doelgerichte enkelvoudige fits  doel = a*g + b*1 + c*n + d*n^2 + e*isqrt(n), exact op alle', N, 'punten ==')
    targets = {'p+q': lambda n, p, q: p + q, 'p^2+q^2': lambda n, p, q: p * p + q * q,
               '2^p+2^q': lambda n, p, q: 2**p + 2**q, 'q-p': lambda n, p, q: q - p,
               'p(q-1)': lambda n, p, q: p * (q - 1), 'p': lambda n, p, q: p, 'q': lambda n, p, q: q}
    small = [bcols[bnames.index(nm)] for nm in ['1', 'n', 'n^2', 'isqrt(n)']]
    for tname, tf in targets.items():
        y = [tf(*c) for c in cases]
        hits = []
        for key, names in seen.items():
            c, err = solve_exact([list(key)] + small, y)
            if c is not None and c[0] != 0:
                hits.append((names[0], fmt_lin(c, ['g', '1', 'n', 'n^2', 'isqrt(n)']), len(names)))
        P(f'\n  doel {tname}: {len(hits)} verschillende feature-vectoren geven een exacte fit')
        for nm, s, cnt in sorted(hits)[:40]:
            P(f'    {tname} = {s}      met g = {nm}' + (f'  (+{cnt-1} equivalente features)' if cnt > 1 else ''))
        if len(hits) > 40: P(f'    ... ({len(hits)-40} meer)')

    # paren onder de onverklaarde features (met basis 1, n, isqrt) voor p+q
    P('\n== Paren van ONVERKLAARDE features: p+q = a*g1 + b*g2 + c + d*n + e*isqrt(n) ==')
    un = [list(k) for k, names in seen.items() if names in unexplained]
    un_names = [names[0] for k, names in seen.items() if names in unexplained]
    y = [p + q for n, p, q in cases]
    nh = 0
    for i in range(len(un)):
        for j in range(i + 1, len(un)):
            c, err = solve_exact([un[i], un[j]] + small, y)
            if c is not None and c[0] != 0 and c[1] != 0:
                nh += 1
                if nh <= 20: P(f'  p+q = {fmt_lin(c, ["g1","g2","1","n","n^2","isqrt(n)"])}   g1={un_names[i]}  g2={un_names[j]}')
    P(f'  {nh} treffers onder {len(un)*(len(un)-1)//2} paren')

def extra_checks(train):
    P('\n== Extra controles (training, n<=2000) ==')
    # 1. cumulatief: som_{b=1}^{n} (n mod b) = n^2 - som_{k<=n} sigma(k)
    ok = 0
    sig_cum = 0
    sig = {}
    for n, p, q in train[:50]:
        lhs = sum(n % b for b in range(1, n + 1))
        rhs = n * n - sum(sigma(k) for k in range(1, n + 1))
        ok += lhs == rhs
    P(f'  som_b (n mod b) = n^2 - som_{{k<=n}} sigma(k):  {ok}/50')
    # 2. nullen-telling
    ok = 0; ok2 = 0; ok3 = 0; ok4 = 0; ok5 = 0; ok6 = 0
    for n, p, q in train:
        Zn = sum(digits(n, b).count(0) for b in range(2, n + 1))
        Zm = sum(digits(n - 1, b).count(0) for b in range(2, n))
        ok += (Zn - Zm) == 4 - int((q - 1) % p == 0) - tau(n - 1)
        # aantal grondtallen met twee gelijke cijfers 'dd'
        rep = [b for b in range(2, n + 1) if len(digits(n, b)) == 2 and len(set(digits(n, b))) == 1]
        ok2 += rep == [q - 1, n - 1]
        # aantal grondtallen waarin n op 0 eindigt, en hun som
        z = [b for b in range(2, n + 1) if n % b == 0]
        ok3 += (len(z) == 3 and sum(z) == n + p + q)
        # aantal grondtallen met cijfersom 2
        ok4 += sum(1 for b in range(2, n + 1) if sum(digits(n, b)) == 2) == sum(1 for b in range(2, n) for j in range(1, 12) if b**j == n - 1)
        # leidend cijfer verschil = 2
        Ln = sum(digits(n, b)[-1] for b in range(2, n + 1)); Lm = sum(digits(n - 1, b)[-1] for b in range(2, n))
        ok5 += (Ln - Lm) == 2
        # harmonische variant: som_b (s_b(n)-s_b(n-1))/(b-1)  (b=n: s_n(n)/(n-1))  = H_{n-1} - d(n) + 2
        H = sum(Fraction(1, k) for k in range(1, n))
        lhs = sum(Fraction(sum(digits(n, b)) - sum(digits(n - 1, b)), b - 1) for b in range(2, n)) + Fraction(1, n - 1)
        ok6 += lhs == H - 4 + 2
    P(f'  Z(n)-Z(n-1) = 4 - [p|q-1] - d(n-1)  (Z = aantal nullen, alle grondtallen):  {ok}/{len(train)}')
    P(f'  grondtallen waarin n = "dd" (twee gelijke cijfers) zijn precies q-1 en n-1:  {ok2}/{len(train)}')
    P(f'  grondtallen waarin n op 0 eindigt: precies 3 stuks, som = n+p+q:  {ok3}/{len(train)}')
    P(f'  #grondtallen met cijfersom 2 = #(b,j) met b^j = n-1:  {ok4}/{len(train)}')
    P(f'  som leidende cijfers: F(n)-F(n-1) = 2:  {ok5}/{len(train)}')
    P(f'  som_b (s_b(n)-s_b(n-1))/(b-1) = H_(n-1) - d(n) + 2:  {ok6}/{len(train)}')
    # 3. n^2-versie: A(n^2)-A(n^2-1) = n^2 + 9 - 2S - S^2 - nS  (n<=300)
    ok = 0; tot = 0
    for n, p, q in train:
        if n > 300: break
        m = n * n; S = p + q
        D = sum(sum(digits(m, b)) for b in range(2, m + 1)) - sum(sum(digits(m - 1, b)) for b in range(2, m))
        tot += 1; ok += D == m + 9 - 2 * S - S * S - n * S
    P(f'  A(n^2)-A(n^2-1) = n^2 + 9 - 2S - S^2 - nS  (S=p+q), n<=300:  {ok}/{tot}')
    # 4. puzzelwaarden
    P('\n  Puzzelwaarden (15,21,39,55,57):')
    for n in (15, 21, 39, 55, 57):
        p = min(d for d in divisors(n) if d > 1); q = n // p
        fn = fast_sums(n); fm = fast_sums(n - 1)
        A = sum(fn['S1']); Am = sum(fm['S1']); Alt = sum(fn['SA']); Altm = sum(fm['SA'])
        P(f'   n={n}: A(n)={A}, A(n-1)={Am}, f=(n+1-(A-Am))/2={(n+1-(A-Am))//2} | '
          f'Alt(n)={Alt}, Alt(n-1)={Altm}, f=(n-5-(Alt-Altm))/2={(n-5-(Alt-Altm))//2} | '
          f'klein: {fn["S1"][0]}-{fm["S1"][0]} -> p={isqrt(n)-(fn["S1"][0]-fm["S1"][0])}, '
          f'groot: {fn["S1"][1]}-{fm["S1"][1]} -> q={n+1-isqrt(n)-(fn["S1"][1]-fm["S1"][1])} | '
          f'TZ: {sum(fn["TZ"])} -> f={(sum(fn["TZ"])-n+3)//2} | b*s: {sum(fn["SB"])-sum(fm["SB"])} -> p^2+q^2={n*(n+1)//2-1+p+q-(sum(fn["SB"])-sum(fm["SB"]))}')

if __name__ == '__main__':
    main()
