"""
RC22d: the FAIR confound-killer. QS+batch vs CFRAC+batch -- SAME smoothness engine (Bernstein batch),
SAME language (pure Python), SAME candidate accounting. The ONLY difference is VALUE SIZE:
  QS    values ~ M*sqrt(N)  (grow with sieve region)
  CFRAC values < 2*sqrt(N)  (never grow)
Isolates the pure SIZE effect the lens predicts. No numpy sieve anywhere; no unfair unit mismatch.
Report: candidates-to-factor and wall-time for both, across N. Expect CFRAC win ~= yield ratio (~15x), FLAT in N
(same exponent L[1/2], better constant) -- a real, implementation-independent constant lever, NOT an exponent
breach.
"""
import math, random, time, sys
from math import isqrt, gcd, log2
sys.path.insert(0, '.')
from rc22_batch import (cfrac_candidates, batch_smooth_parts, factor_over, gf2_solve, build_fb)
from siqs import primes_upto, legendre
from rc22b_race import rprime

def qs_candidates_stream(N, M):
    """QS candidates ((x+m) mod N, (x+m)^2 - N) for x=1..M. Value ~ 2*x*sqrt(N) (grows with x)."""
    m = isqrt(N) + 1
    out = []
    for x in range(1, M + 1):
        A = (m + x) % N
        V = (m + x) * (m + x) - N
        out.append((A, V))
    return out

def qs_fb(N, B):
    return [2] + [p for p in primes_upto(B) if p != 2 and legendre(N % p, p) == 1]

def batch_factor(N, gen, fb, cap, batch=4000):
    """Generic: collect relations from candidate stream gen (list of (A,V)) using batch smoothness."""
    zprod = 1
    for p in fb: zprod *= p
    need = len(fb) + 20
    rels = []
    cands_used = 0
    t0 = time.perf_counter()
    for start in range(0, len(gen), batch):
        chunk = gen[start:start + batch]
        cands_used += len(chunk)
        vals = [V for (A, V) in chunk]
        parts = batch_smooth_parts(vals, zprod)
        for (A, V), part in zip(chunk, parts):
            if part == abs(V):
                f = factor_over(fb, V)
                if f is not None:
                    rels.append((A, f, 1 if V > 0 else -1))
        if len(rels) >= need:
            fac = gf2_solve(rels, N)
            if fac and 1 < fac < N and N % fac == 0:
                return fac, cands_used, len(rels), time.perf_counter() - t0
    fac = gf2_solve(rels, N)
    return fac, cands_used, len(rels), time.perf_counter() - t0

if __name__ == "__main__":
    rng = random.Random(22444)
    print("== RC22d: FAIR same-engine same-language -- QS+batch vs CFRAC+batch (isolates VALUE SIZE) ==\n")
    print(f"  {'bits':>4} {'N~2^':>6} {'B':>6} {'|FB|':>5} | "
          f"{'CF cands':>9} {'CF secs':>8} {'CF ok':>5} | {'QS cands':>9} {'QS secs':>8} {'QS ok':>5} | "
          f"{'cand QS/CF':>10} {'time QS/CF':>10}")
    for bits in (20, 25, 30, 35, 40, 45):   # N = 40..90 bit
        N = rprime(bits, rng) * rprime(bits, rng)
        B = int(int(math.exp(0.5 * math.sqrt(math.log(N) * math.log(math.log(N))))) * 4 + 40)
        fb_cf = build_fb(N, B, 1)
        fb_qs = qs_fb(N, B)
        cap = 4000000
        # CFRAC
        cf = cfrac_candidates(N, 1, cap)
        cf_fac, cf_c, cf_r, cf_s = batch_factor(N, cf, fb_cf, cap)
        # QS: need enough x; M up to cap
        Mqs = cap
        qs = qs_candidates_stream(N, min(Mqs, max(200000, cf_c * 400)))
        qs_fac, qs_c, qs_r, qs_s = batch_factor(N, qs, fb_qs, cap)
        cr = (qs_c / cf_c) if cf_c else float('nan')
        tr = (qs_s / cf_s) if cf_s else float('nan')
        print(f"  {2*bits:>4} {log2(N):>6.1f} {B:>6} {len(fb_cf):>5} | "
              f"{cf_c:>9} {cf_s:>8.2f} {str(bool(cf_fac)):>5} | {qs_c:>9} {qs_s:>8.2f} {str(bool(qs_fac)):>5} | "
              f"{cr:>9.1f}x {tr:>9.1f}x")
        sys.stdout.flush()
    print("\n  Same engine, same language. cand QS/CF and time QS/CF isolate the pure VALUE-SIZE advantage.")
    print("  Expect ~constant (FLAT in N) ratio => same exponent L[1/2], CFRAC better constant. Not an exponent breach.")
