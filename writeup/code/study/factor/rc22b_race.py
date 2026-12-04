"""
RC22b: direct factor-race, CFRAC+Bernstein-batch vs our SIQS (rc16b_fast), same N, across sizes.
Reports: wall-time, candidates consumed, relations, for each -> the headline P22-3(B).
Caveat disclosed: SIQS sieve is numpy/C-vectorized; CFRAC+batch is pure-Python bigint. So wall-time favours SIQS
by a language constant; the IMPLEMENTATION-INDEPENDENT number is CANDIDATES-to-factor.
"""
import math, random, time, sys
from math import isqrt, gcd, log2
sys.path.insert(0, '.')
from rc22_batch import (cfrac_candidates, batch_smooth_parts, factor_over, gf2_solve, build_fb)
from siqs import primes_upto, params, legendre
from rc16b_fast import siqs_fast

def cfrac_factor(N, Bmult=4.0, batch=4000, cap=400000):
    """Collect CFRAC relations with batch smoothness until solvable; return (factor, cands_used, rels, secs)."""
    B = int(math.exp(0.5 * math.sqrt(math.log(N) * math.log(math.log(N))))) * Bmult + 40
    B = int(B)
    fb = build_fb(N, B, 1)
    zprod = 1
    for p in fb: zprod *= p
    need = len(fb) + 20
    t0 = time.perf_counter()
    rels = []
    cands_used = 0
    # generate all CF candidates up to cap in one stream, process in batches
    allc = cfrac_candidates(N, 1, cap)
    for start in range(0, len(allc), batch):
        chunk = allc[start:start + batch]
        cands_used += len(chunk)
        vals = [d for (A, d) in chunk]
        parts = batch_smooth_parts(vals, zprod)
        for (A, d), part in zip(chunk, parts):
            if part == abs(d):
                f = factor_over(fb, d)
                if f is not None:
                    rels.append((A, f, 1 if d > 0 else -1))
        if len(rels) >= need:
            fac = gf2_solve(rels, N)
            if fac and 1 < fac < N and N % fac == 0:
                return fac, cands_used, len(rels), time.perf_counter() - t0
    # final attempt
    fac = gf2_solve(rels, N)
    secs = time.perf_counter() - t0
    if fac and 1 < fac < N and N % fac == 0:
        return fac, cands_used, len(rels), secs
    return None, cands_used, len(rels), secs

def rprime(bits, rng):
    from sympy import isprime
    while True:
        x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if isprime(x): return x

if __name__ == "__main__":
    rng = random.Random(222)
    print("== RC22b: factor-race CFRAC+batch vs SIQS (same N) ==")
    print("   caveat: SIQS sieve = numpy/C; CFRAC+batch = pure-Python. Compare CANDIDATES (impl-independent) "
          "AND wall-time.\n")
    print(f"  {'bits':>4} {'N~2^':>6} | {'CFRAC cands':>11} {'rels':>5} {'secs':>7} {'fac?':>4} | "
          f"{'SIQS cands':>10} {'secs':>7} {'fac?':>4} | {'cand ratio SIQS/CFRAC':>21}")
    for bits in (20, 25, 30, 35, 40):
        N = rprime(bits, rng) * rprime(bits, rng)
        # CFRAC
        cf_fac, cf_cands, cf_rels, cf_secs = cfrac_factor(N)
        # SIQS
        t0 = time.perf_counter()
        res, stats = siqs_fast(N, use_lp=True, verbose=False, time_limit=120)
        sq_secs = time.perf_counter() - t0
        Bq, Mq, sq = params(N)
        sq_cands = stats.get('npolys', 0) * (2 * Mq + 1)   # candidates = polys * interval length
        sq_fac = bool(res)
        # candidate ratio if we have it
        ratio = (sq_cands / cf_cands) if (sq_cands and cf_cands) else float('nan')
        print(f"  {2*bits:>4} {log2(N):>6.1f} | {cf_cands:>11} {cf_rels:>5} {cf_secs:>7.2f} "
              f"{str(bool(cf_fac)):>4} | {str(sq_cands):>10} {sq_secs:>7.2f} {str(sq_fac):>4} | {ratio:>21.2f}")
        sys.stdout.flush()
    print("\n  (SIQS candidate count pulled from stats dict; printed keys below if missing)")
    print("  stats keys:", list(stats.keys()))
