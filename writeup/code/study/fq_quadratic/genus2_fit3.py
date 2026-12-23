"""Targeted exact fits of the genus-2 sums (genus2_fast*.log), # = q^4 (q-1).
G_m/#  (even m):  Laurent q^1..q^-4  +  sum over weights k <= m+2 of  S_k(q) * (q+1)/q^j  (j in 2..5, one j per weight; also plain q^-j).
H_n/#  (n = 7, 11, 13):  Laurent q^n..q^-4  +  S_k(q) q^-j for the elliptic weights k <= 2n+2 that are nonzero and for the
                           Saito-Kurokawa weight 2n+4, j in -1..5, one j per weight, at most one extra q-power per weight.
Exactness is judged on held-out primes (at least 2).  S_k = Tr(T_q | S_k), from q-expansions (hecke_trace.py).
"""
import re, sys, itertools
from sympy import Matrix, Rational
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from hecke_trace import basics, trace, dim_S

data = {}
for fn in ['genus2_fast.log', 'genus2_fast_big.log']:
    try:
        for line in open('/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/' + fn):
            m = re.match(r'q=\s*(\d+) #=(\d+) G_m\(even m<=20\)=\[(.*?)\] H_n\(n=7,11,13\)=\[(.*?)\]', line)
            if m: data[int(m.group(1))] = ([int(x) for x in m.group(3).split(',')], [int(x) for x in m.group(4).split(',')])
    except FileNotFoundError: pass
ps = sorted(data); print('primes', ps, flush=True)
N = 80; D_, E4, E6 = basics(N)
TR = {}
def S(k, q):
    if dim_S(k) == 0: return 0
    if (k, q) not in TR: TR[(k, q)] = int(trace(k, q, N, D_, E4, E6))
    return TR[(k, q)]

def try_fit(y, cols):
    if len(cols) > len(ps) - 2: return None
    fitq = ps[:len(cols)]; testq = ps[len(cols):]
    A = Matrix([[c[0](q) for c in cols] for q in fitq]); b = Matrix([y[q] for q in fitq])
    try: sol = A.solve(b)
    except Exception: return None
    if all(sum(sol[i] * c[0](q) for i, c in enumerate(cols)) == y[q] for q in testq): return sol, len(testq)
    return None

def laurent(hi, lo): return [(lambda q, j=j: Rational(q) ** j, 'q^%d' % j) for j in range(hi, lo - 1, -1)]

def report(name, res, cols):
    if res is None: print('%s: no exact fit' % name, flush=True); return
    sol, held = res
    print('%s = %s   [%d held out]' % (name, ' + '.join('(%s) %s' % (sol[i], c[1]) for i, c in enumerate(cols) if sol[i] != 0), held), flush=True)

if __name__ == '__main__':
    for i, m in enumerate(range(2, 21, 2)):
        y = {q: Rational(data[q][0][i], q**4 * (q - 1)) for q in ps}
        weights = [k for k in range(12, m + 3, 2) if dim_S(k) > 0]
        found = None
        for lo in (-2, -3, -4):
            for hi in (0, 1, 2):
                base = laurent(hi, lo)
                opts = [[(lambda q, k=k, j=j: Rational(S(k, q)) * Rational(q + 1) / q**j, 'S%d (q+1)/q^%d' % (k, j)) for j in range(1, 7)] +
                        [(lambda q, k=k, j=j: Rational(S(k, q)) / q**j, 'S%d /q^%d' % (k, j)) for j in range(0, 7)] for k in weights]
                for choice in itertools.product(*opts) if weights else [()]:
                    cols = base + list(choice)
                    r = try_fit(y, cols)
                    if r: found = (r, cols); break
                if found: break
            if found: break
        report('G_%d/#' % m, found[0] if found else None, found[1] if found else [])
    for i, n in enumerate((7, 11, 13)):
        y = {q: Rational(data[q][1][i], q**4 * (q - 1)) for q in ps}
        weights = [k for k in range(12, 2 * n + 5, 2) if dim_S(k) > 0]
        found = None
        for lo in (-2, -3, -4):
            base = laurent(n, lo)
            opts = [[(lambda q, k=k, j=j: Rational(S(k, q)) / q**j, 'S%d /q^%d' % (k, j)) for j in range(-2, 7)] +
                    [(lambda q, k=k, j=j: Rational(S(k, q)) * Rational(q + 1) / q**j, 'S%d (q+1)/q^%d' % (k, j)) for j in range(-1, 7)] for k in weights]
            for choice in itertools.product(*opts):
                cols = base + list(choice)
                r = try_fit(y, cols)
                if r: found = (r, cols); break
            if found: break
        report('H_%d/#' % n, found[0] if found else None, found[1] if found else [])
