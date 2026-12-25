"""C locator `next` vs gmpy2.next_prime on consecutive primes from x0."""
import sys, subprocess, re, time, gmpy2
x0 = int(float(sys.argv[1])); n = int(sys.argv[2])
p = int(gmpy2.next_prime(x0)); bad = 0; Q = 0; O = 0; T = 0.0; gaps = 0
for i in range(n):
    t = time.time()
    out = subprocess.run(['./winpar', 'next', str(p)], capture_output=True, text=True).stdout
    T += time.time() - t
    q = int(re.search(r'= (\d+)', out).group(1)); Q += int(re.search(r'queries=(\d+)', out).group(1)); O += int(re.search(r'ops=(\d+)', out).group(1))
    ref = int(gmpy2.next_prime(p))
    if q != ref: bad += 1; print("WRONG", p, q, ref, flush=True)
    gaps += ref - p; p = ref
print(f"x0={x0:g} primes={n} wrong={bad} mean_gap={gaps/n:.1f} queries/prime={Q/n:.2f} ops/prime={O/n:.3g} sec/prime={T/n:.3f}", flush=True)
