"""Ronde 16, idee 10: formule-census. Hoeveel korte uitdrukkingen in n passen de vijf makerrijen exact?
Bladeren {n,1,2,3,4}; unair {sqrt, 4e-machtswortel, rond, vloer, plafond}; binair {+,-,*,/,mod}.
Alles exact in Fractions; sqrt/4e-wortel alleen exact (kwadraat/vierde macht van rationaal), anders ongeldig
(variant B: sqrt met float-afronding naar 12 decimalen, als Fraction)."""
import sys, time, math
sys.path.insert(0, '.')
from fractions import Fraction as Fr
from r14_common import RIJEN, controle

T0 = time.time()
MAKER = RIJEN[:5]
ALLE7 = RIJEN
CTRL = [(n, f) for (n, p, q, f, b) in controle(50)]
# evaluatiepunten: 5 maker, 2 extra rijen, 91 controles, plus gat 1225
PUNTEN = [n for n, f in ALLE7] + [n for n, f in CTRL if n not in dict(ALLE7)] + [1225]
IDX = {n: i for i, n in enumerate(PUNTEN)}
DOEL = {n: f for n, f in ALLE7}; DOEL.update({n: f for n, f in CTRL}); DOEL[1225] = 6
N5 = 5; N7 = 7

def exact_root(x, k):
    if x < 0: return None
    num, den = x.numerator, x.denominator
    rn = round(num ** (1.0 / k)) if num < 10**15 else None
    if rn is None: return None
    # exacte controle met isqrt-achtige zoek
    for c in (rn - 1, rn, rn + 1):
        if c >= 0 and c ** k == num:
            for d in (round(den ** (1.0 / k)) - 1, round(den ** (1.0 / k)), round(den ** (1.0 / k)) + 1):
                if d > 0 and d ** k == den: return Fr(c, d)
            return None
    return None

def rond(x): return Fr(math.floor(x + Fr(1, 2)))

def iroot(x, k):
    """vloer van k-de wortel van niet-negatieve Fraction (exact voor gehele x via isqrt, anders float)."""
    if x < 0: return None
    if x.denominator == 1:
        v = x.numerator
        r = math.isqrt(v) if k == 2 else math.isqrt(math.isqrt(v))
        while (r + 1) ** k <= v: r += 1
        while r ** k > v: r -= 1
        return r, (r ** k == v)
    fl = float(x) ** (1.0 / k); r = math.floor(fl + 1e-12)
    return r, (Fr(r) ** k == x)
def vloer_w(x, k):
    t = iroot(x, k); return None if t is None else Fr(t[0])
def plaf_w(x, k):
    t = iroot(x, k); return None if t is None else Fr(t[0] if t[1] else t[0] + 1)
def rond_w(x, k):
    t = iroot(x, k)
    if t is None: return None
    r = t[0]
    return Fr(r if (x - Fr(r) ** k) <= (Fr(r + 1) ** k - x) else r + 1)

UNAIR = {
    'sqrt': lambda x: exact_root(x, 2),
    'root4': lambda x: exact_root(x, 4),
    'rond': rond,
    'vloer': lambda x: Fr(math.floor(x)),
    'plaf': lambda x: Fr(math.ceil(x)),
    'vloer_sqrt': lambda x: vloer_w(x, 2), 'plaf_sqrt': lambda x: plaf_w(x, 2), 'rond_sqrt': lambda x: rond_w(x, 2),
    'vloer_root4': lambda x: vloer_w(x, 4), 'plaf_root4': lambda x: plaf_w(x, 4), 'rond_root4': lambda x: rond_w(x, 4),
}
def bdiv(a, b): return None if b == 0 else a / b
def bmod(a, b):
    if b == 0: return None
    q = math.floor(a / b); return a - q * b
BINAIR = {'+': lambda a, b: a + b, '-': lambda a, b: a - b, '*': lambda a, b: a * b, '/': bdiv, 'mod': bmod}

def ev_vec(fn, vecs):
    out = []
    for args in zip(*vecs):
        try:
            v = fn(*args)
        except (OverflowError, ValueError, ZeroDivisionError):
            return None
        if v is None: return None
        if abs(v.numerator) > 10**40 or v.denominator > 10**40: return None
        out.append(v)
    return tuple(out)

# niveau k: dict waardevector -> kortste expressie (string). Dedup globaal over alle niveaus.
gezien = {}
niveaus = {}
def voeg(k, vec, expr):
    if vec in gezien: return False
    gezien[vec] = expr; niveaus.setdefault(k, {})[vec] = expr; return True

nvec = tuple(Fr(n) for n in PUNTEN)
voeg(1, nvec, 'n')
for c in (1, 2, 3, 4):
    voeg(1, tuple(Fr(c) for _ in PUNTEN), str(c))

KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 7
TIJDLIMIET = 24.0
teller = {}
for k in range(2, KMAX + 1):
    if time.time() - T0 > TIJDLIMIET: print(f"tijdslimiet bij k={k}; stop"); KMAX = k - 1; break
    nieuw = 0
    # unair op niveau k-1
    for vec, expr in list(niveaus.get(k - 1, {}).items()):
        for naam, fn in UNAIR.items():
            r = ev_vec(fn, [vec])
            if r is not None and voeg(k, r, f"{naam}({expr})"): nieuw += 1
    # binair: niveaus i + j = k - 1
    for i in range(1, k - 1):
        j = k - 1 - i
        if j < 1: continue
        for va, ea in list(niveaus.get(i, {}).items()):
            for vb, eb in list(niveaus.get(j, {}).items()):
                for naam, fn in BINAIR.items():
                    if naam in ('+', '*') and i > j: continue  # commutatief: één volgorde
                    r = ev_vec(fn, [va, vb])
                    if r is not None and voeg(k, r, f"({ea} {naam} {eb})"): nieuw += 1
        if time.time() - T0 > TIJDLIMIET: break
    teller[k] = nieuw
    print(f"k={k}: {nieuw} nieuwe waardevectoren, totaal {len(gezien)}, t={time.time()-T0:.1f}s", flush=True)

# census
doelvec = [Fr(DOEL[n]) for n in PUNTEN]
pass5 = []; pass7 = []; pass98 = []
for vec, expr in gezien.items():
    if all(vec[i] == doelvec[i] for i in range(N5)):
        pass5.append((len(expr), expr, vec))
        if all(vec[i] == doelvec[i] for i in range(N7)):
            pass7.append((len(expr), expr, vec))
            if all(vec[i] == doelvec[i] for i in range(len(PUNTEN) - 1)):
                pass98.append((len(expr), expr, vec))
pass5.sort(); pass7.sort(); pass98.sort()
print(f"\nZoekruimte: {len(gezien)} verschillende waardevectoren (uitdrukkingen tot {KMAX} knopen, dedup op waarde).")
print(f"Passen de 5 makerrijen exact: {len(pass5)}")
print(f"  waarvan ook rij 6 en 7 (13225->14, 43681->15): {len(pass7)}")
print(f"  waarvan ook alle 91 controles (98/98): {len(pass98)}")
# telling per niveau
def niveau_van(expr):
    for k, d in niveaus.items():
        if expr in d.values(): return k
print("\nSchijnformules per aantal knopen (passen 5, niet 98):")
from collections import Counter
cnt = Counter(niveau_van(e) for _, e, v in pass5)
for k in sorted(cnt): print(f"  k={k}: {cnt[k]}")
print("\nDe 10 kortste formules die de 5 makerrijen passen, met voorspelling voor 1225 (waar: 6), 13225 (14), 43681 (15):")
gi = IDX[1225]; i6 = IDX[13225]; i7 = IDX[43681]
for L, expr, vec in pass5[:10]:
    print(f"  {expr:45s} 1225->{vec[gi]}  13225->{vec[i6]}  43681->{vec[i7]}")
if pass7:
    print("\nFormules die alle 7 rijen passen:")
    for L, expr, vec in pass7[:10]:
        fouten = sum(1 for i in range(len(PUNTEN) - 1) if vec[i] != doelvec[i])
        print(f"  {expr:45s} fouten op 98: {fouten}, 1225->{vec[gi]}")
if pass98:
    print("\n!!! FORMULES DIE 98/98 HALEN:")
    for L, expr, vec in pass98: print("  ", expr)
# voorspellingen voor 1225 onder de 5-passers
voorsp = Counter(vec[gi] for _, e, vec in pass5)
print("\nVoorspelling voor het gat 1225 door alle 5-passers (waar 6):")
for v, c in voorsp.most_common(8): print(f"  1225 -> {v}: {c} formules")
# hoeveel passen 4 van 5? kalibratie van 'toeval'
pass4 = sum(1 for vec in gezien if sum(vec[i] == doelvec[i] for i in range(N5)) >= 4)
pass3 = sum(1 for vec in gezien if sum(vec[i] == doelvec[i] for i in range(N5)) >= 3)
print(f"\nKalibratie: >=3 van 5 maker-rijen goed: {pass3}; >=4 van 5: {pass4}; 5 van 5: {len(pass5)}")
best = sorted(((sum(vec[i] == doelvec[i] for i in range(N5)), -len(e), e, vec) for vec, e in gezien.items()), reverse=True)[:12]
print("\nBeste gedeeltelijke passers (aantal van 5 makerrijen goed, formule, aantal goed op 98):")
for sc, L, e, vec in best:
    g98 = sum(vec[i] == doelvec[i] for i in range(len(PUNTEN) - 1))
    print(f"  {sc}/5  {e:50s} {g98}/98")
print(f"\nLooptijd {time.time()-T0:.1f} s")
