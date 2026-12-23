"""Lane E, experiment 1: additive closure of Beurling worlds (pilot of 23 Dec).
For each world: integers S <= X; fraction of sums s_i + s_j (<= X) within eps of some s_k; same for products (control,
must be 1 exactly up to float noise); Poisson baseline 2*eps*density.  Frozen expectation (written before the run):
exact worlds -> 1 for every eps; wrong-seed worlds -> baseline (about 2 eps) for eps <= 1e-3, i.e. no additive structure.
Kill criterion: if a wrong-seed world shows closure > 10 x baseline at eps = 1e-3, additivity is NOT the discriminator.
"""
import sys, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/pilots/worlds_23dec')
import lib

def closure(S, X, eps, op='sum', nmax=400000):
    S = S[S <= X]
    n = len(S)
    rng = np.random.default_rng(0)
    i = rng.integers(0, n, nmax); j = rng.integers(0, n, nmax)
    v = S[i] + S[j] if op == 'sum' else S[i] * S[j]
    v = v[v <= X]
    k = np.searchsorted(S, v)
    k = np.clip(k, 1, n - 1)
    d = np.minimum(np.abs(S[k] - v), np.abs(S[k - 1] - v))
    return np.mean(d <= eps * np.maximum(1.0, 1.0)), len(v)

def main(X):
    worlds = {
        'real (1,1)': lib.greedy([], 1.0, 1.0, X),
        'odd (1/2,1/2)': lib.greedy([], 0.5, 0.5, X),
        'seed 2.1': lib.greedy([2.1], 1.0, 1.0, X),
        't=0.99': lib.greedy([], 1.0, 0.99, X),
        't=0.5': lib.greedy([], 1.0, 0.5, X),
        'seed 2,3.3': lib.greedy([2.0, 3.3], 1.0, 1.0, X),
        'seed 2,3,5,7,11.5': lib.greedy([2, 3, 5, 7, 11.5], 1.0, 1.0, X),
    }
    print('X =', X)
    print('%-20s %8s | %10s %10s %10s | %10s | %8s' % ('world', 'n_int', 'sum 1e-9', 'sum 1e-3', 'sum 1e-2', 'prod 1e-9', 'base1e-3'))
    ok = True
    for name, (P, S) in worlds.items():
        dens = len(S) / X
        row = [closure(S, X, e, 'sum')[0] for e in (1e-9, 1e-3, 1e-2)]
        pr = closure(S, X, 1e-9, 'prod')[0]
        base = 2 * 1e-3 * dens
        print('%-20s %8d | %10.5f %10.5f %10.5f | %10.5f | %8.5f' % (name, len(S), *row, pr, base))
        if pr < 0.999: ok = False; print('  FAIL: products not closed in', name)
        exact = name.startswith('real') or name.startswith('odd')
        if exact and row[0] < 0.999: ok = False; print('  FAIL: exact world not additively closed')
        if not exact and row[1] > 10 * base: print('  NOTE: wrong world with additive structure (kill criterion):', name)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 1e5)
