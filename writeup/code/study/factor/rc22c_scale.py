"""
RC22c: the DECISIVE scaling test. Does CFRAC+batch's advantage over SIQS GROW, HOLD, or SHRINK with N?
Textbook: CFRAC L[1/2,sqrt2] must eventually LOSE to QS L[1/2,1]. If our win shrinks/reverses -> small-scale
artifact. If it holds/grows to 90-120 bit -> genuinely interesting (batch smoothness changed the race).
Report time, candidates, |FB| for both; also candidates/|FB| (relations-efficiency proxy).
"""
import math, random, time, sys
from math import log2
sys.path.insert(0, '.')
from rc22b_race import cfrac_factor, rprime
from siqs import params
from rc16b_fast import siqs_fast

if __name__ == "__main__":
    rng = random.Random(2222)
    print("== RC22c: scaling CFRAC+batch vs SIQS to larger N (does the win hold?) ==\n")
    print(f"  {'bits':>4} {'N~2^':>6} | {'CF cands':>9} {'CF secs':>8} {'CF fac':>6} | "
          f"{'SIQS cands':>10} {'SIQS secs':>9} {'SQ fac':>6} | {'time CF<SIQS':>12} {'cand ratio':>10}")
    for bits in (40, 45, 50, 55, 60):   # N = 80..120 bit
        N = rprime(bits, rng) * rprime(bits, rng)
        cf_fac, cf_cands, cf_rels, cf_secs = cfrac_factor(N, cap=2000000)
        t0 = time.perf_counter()
        res, stats = siqs_fast(N, use_lp=True, verbose=False, time_limit=200)
        sq_secs = time.perf_counter() - t0
        Bq, Mq, sqp = params(N)
        sq_cands = stats.get('npolys', 0) * (2 * Mq + 1)
        speed = (sq_secs / cf_secs) if cf_secs > 0 else float('nan')
        cratio = (sq_cands / cf_cands) if cf_cands else float('nan')
        print(f"  {2*bits:>4} {log2(N):>6.1f} | {cf_cands:>9} {cf_secs:>8.2f} {str(bool(cf_fac)):>6} | "
              f"{sq_cands:>10} {sq_secs:>9.2f} {str(bool(res)):>6} | {speed:>11.2f}x {cratio:>9.1f}x")
        sys.stdout.flush()
    print("\n  time CF<SIQS = SIQS_secs/CF_secs (>1 => CFRAC faster). GATE: does it grow (escalate) or shrink?")
