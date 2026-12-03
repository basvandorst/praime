"""RC16b follow-up: updated SIQS-vs-rho crossover with the fast resieving SIQS."""
import time, random
from measure import brent_rho
from rc16b_fast import siqs_fast, randprime

rng=random.Random(909)
print("== fast SIQS (resieve+1LP) vs Brent rho ==")
print(f"  {'bits':>5} | {'rho':>12} | {'SIQS-fast':>12} | winner")
for bits in (46,48,50,52):     # 92,96,100,104-bit N
    p=randprime(bits,rng); q=randprime(bits,rng); N=p*q
    t0=time.time(); f,it=brent_rho(N, max_iter=200_000_000); tr=time.time()-t0
    t0=time.time(); r,st=siqs_fast(N, use_lp=True, time_limit=400); tf=time.time()-t0
    okr=f and N%f==0; okq=r and r[0]*r[1]==N
    win = "SIQS" if (okq and (not okr or tf<tr)) else ("rho" if okr else "neither")
    print(f"  {2*bits:>5} | {tr:>10.2f}s | {tf:>10.2f}s | {win}  (rho ok={okr} iters={it}, SIQS ok={okq})",
          flush=True)
