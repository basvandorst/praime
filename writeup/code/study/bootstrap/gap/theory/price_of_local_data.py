# The price of local data (21 December 2026).  For the class of gap_cert.md (entire, real archimedean type, GRH), the
# largest T such that the convex certificate proves "a zero with |gamma| < T" depends on which local hypotheses are
# imposed at the primes p <= X.  Settings: radius R_p (|alpha_j(p)| <= R_p; R_p = p is Lemma 0, no hypothesis; R_p = 1 is
# Ramanujan) or the Hecke data of Delta fixed at p (sigma_p a point mass).  T*(setting) is found by bisection on T with
# the LP of gap.py (floats, Rayleigh-Ritz level; NOT certified).  Usage: price_of_local_data.py [X] > log
import sys, os, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from gap import Gap, shift_grid
tau = {2: -24, 3: 252, 5: 4830, 7: -16744, 11: 534612, 13: -577738, 17: -6905934, 19: 10661420, 23: 18643272, 29: 128406630, 31: -52843168}

def make(X, radius, fixed, pole=0):
    """radius: dict p -> R_p (default 1); fixed: set of primes where Delta's data is imposed; pole=1 admits zeta's pole."""
    g = Gap(X, shift_grid('real'), pole=pole)
    rows = []
    for (p, m) in g.pp:
        if p in fixed:
            th = np.arccos(tau[p]/(2*p**5.5)); rows.append(np.full(len(g.th), np.cos(m*th)))
        else:
            rows.append(radius.get(p, 1.0)**m*np.cos(m*g.th))
    g.cosm = np.array(rows) if rows else np.zeros((0, len(g.th)))
    if not rows: g.S = np.zeros((0, g.n, g.n)); g.pidx = np.zeros(0, int)
    return g

def tstar(X, radius, fixed, lo, hi, log, flo=None, fhi=None, width=0.01, maxev=9, pole=0):
    """threshold T* with t*(T) < 0 for T > T* (a zero below T is easier to force as T grows).  Bisection until both
    ends of the bracket have known signs, then Illinois regula falsi; returns (lo, hi) with T* in (lo, hi]."""
    def f(T):
        t0 = time.time(); g = make(X, radius, fixed, pole); lam, t, rd = g.solve(T, rounds=300)
        print('   T %.4f: t* = %+.3e (%d rounds, %.0fs)  %s' % (T, t, rd, time.time() - t0, g.describe()[:70]), file=log, flush=True)
        return t
    side = 0
    for _ in range(maxev):
        if hi - lo < width: break
        if flo is None or fhi is None: T = (lo + hi)/2
        else:
            T = hi - fhi*(hi - lo)/(fhi - flo); T = min(max(T, lo + 0.1*(hi - lo)), hi - 0.1*(hi - lo))
        v = f(T)
        if v < -1e-7:
            hi, fhi = T, v
            if side == -1 and flo is not None: flo *= 0.5
            side = -1
        else:
            lo, flo = T, v
            if side == 1 and fhi is not None: fhi *= 0.5
            side = 1
    return lo, hi, flo, fhi

if __name__ == '__main__':
    X = float(sys.argv[1]) if len(sys.argv) > 1 else 32.0
    P = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    trivial = {p: float(p) for p in P}
    settings = [
        ('CONTROL: pole admitted (zeta in the class), no prime terms', 1.99, {}, 'pole'),
        ('no prime terms (support below log 2)', 1.99, {}, set()),
        ('no local hypothesis (R_p = p)', X, trivial, set()),
        ('Ramanujan at 2 only', X, {**trivial, 2: 1.0}, set()),
        ('Ramanujan at 2 and 3', X, {**trivial, 2: 1.0, 3: 1.0}, set()),
        ('Ramanujan at every p <= X', X, {}, set()),
        ('Delta fixed at 2, Ramanujan elsewhere', X, {}, {2}),
        ('Delta fixed at 2, 3', X, {}, {2, 3}),
        ('Delta fixed at 2, 3, 5', X, {}, {2, 3, 5}),
        ('Delta fixed at p <= 13', X, {}, {2, 3, 5, 7, 11, 13}),
        ('Delta fixed at p <= 31', X, {}, set(P)),
    ]
    log = sys.stdout; hi = 24.0
    for name, Xs, radius, fixed in settings:
        # more local data can only lower T*, so the previous upper end brackets the next setting
        print('== %s (X = %g)' % (name, Xs), file=log, flush=True)
        if fixed == 'pole':
            lo, hi, flo, fhi = tstar(Xs, radius, set(), 8.0, 24.0, log, pole=1); print('   T* in (%.4f, %.4f] (zeta: 14.1347)' % (lo, hi), file=log, flush=True); continue
        lo, hi, flo, fhi = tstar(Xs, radius, fixed, 8.0, hi, log)
        print('   T* in (%.4f, %.4f]' % (lo, hi), file=log, flush=True)
