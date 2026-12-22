"""Round 200 (preregister/round200.txt): counts of consecutive prime pairs (p_n, p_{n+1}) = (a, b) mod q,
q = 3, 4, 5, 8, 10, 1e6 < p_n <= x, at the grid x_k = 10^(6 + k/8), by a segmented numpy sieve to 1e10.
Also the octave increments (13 octaves [1e6 2^j, 1e6 2^(j+1))) for the dispersion estimate.
usage: python3 r200.py [XMAX]   -> r200_counts.json (then r200_rules.py applies the registered rules)."""
import sys, json, math, time
import numpy as np

QS = (3, 4, 5, 8, 10)
XMAX = float(sys.argv[1]) if len(sys.argv) > 1 else 1e10
X0 = 1_000_000
GRID = [10 ** (6 + k / 8) for k in range(33) if 10 ** (6 + k / 8) <= XMAX * 1.0000001]
OCT = [X0 * 2 ** j for j in range(14) if X0 * 2 ** j <= XMAX * 1.0000001]      # octave edges
SEG = 100_000_000                                                                # numbers per segment

def small_primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def main():
    t0 = time.time()
    sp = small_primes(int(XMAX ** 0.5) + 1)[1:]          # odd primes
    cuts = sorted(set([X0] + GRID + OCT))                 # record cumulative counts at these p_n thresholds
    cum = {q: {c: np.zeros(q * q, np.int64) for c in cuts} for q in QS}
    run = {q: np.zeros(q * q, np.int64) for q in QS}
    prev = None                                           # last prime of the previous segment
    pending = []
    lo = 3
    while lo <= XMAX + 1000:                              # one extra stretch so that the last p_n <= XMAX has its successor
        hi = min(lo + SEG, int(XMAX) + 1000 + 2)
        # odd numbers in [lo, hi): index i <-> n = lo + 2 i   (lo odd)
        if lo % 2 == 0: lo += 1
        m = (hi - lo + 1) // 2
        seg = np.ones(m, bool)
        for p in sp:
            if p * p >= hi: break
            start = max(p * p, ((lo + p - 1) // p) * p)
            if start % 2 == 0: start += p
            seg[(start - lo) // 2::p] = False
        pr = lo + 2 * np.nonzero(seg)[0]
        if prev is not None:
            pr = np.concatenate(([prev], pr))
        if len(pr) >= 2:
            pn = pr[:-1]; pn1 = pr[1:]
            for q in QS:
                key = (pn % q) * q + (pn1 % q)
                for c in pending:                           # thresholds of the previous segment at or beyond its last prime:
                    if c >= pn[0]:                          # the pair (prev, first prime here) has p_n <= c and was not yet counted
                        cum[q][c][key[0]] += 1
                for c in cuts:
                    if lo - 2 <= c < hi:                   # threshold inside this segment: partial bincount
                        k = np.searchsorted(pn, c, side='right')
                        cum[q][c] = run[q] + np.bincount(key[:k], minlength=q * q)
                run[q] += np.bincount(key, minlength=q * q)
            prev = pr[-1]
        pending = [c for c in cuts if lo - 2 <= c < hi and (prev is not None and c >= prev)]
        lo = hi
        if (lo // SEG) % 10 == 0:
            print("  %.1e  %.0f s" % (lo, time.time() - t0), flush=True)
    out = {'XMAX': XMAX, 'GRID': GRID, 'OCT': OCT, 'X0': X0, 'counts': {}}
    for q in QS:
        out['counts'][q] = {str(c): (cum[q][c] - cum[q][X0]).tolist() for c in cuts if c > X0}   # pairs with X0 < p_n <= c, index a*q+b
    out['time'] = time.time() - t0
    json.dump(out, open('r200_counts.json', 'w'))
    print("done in %.0f s; total pairs at XMAX: %d" % (out['time'], sum(cum[QS[0]][max(cuts)]) - sum(cum[QS[0]][X0])))

if __name__ == '__main__':
    main()
