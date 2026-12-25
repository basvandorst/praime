"""C winpar vs Python winpar vs direct sympy on random windows."""
import sys, random, subprocess, re, time
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h13'); sys.path.insert(0, '/home/bas/praime/writeup/code/study/parity')
from winpar import window_pp_parity, pp_direct
x0 = int(float(sys.argv[1])); n = int(sys.argv[2]); hmax = int(sys.argv[3]); seed = int(sys.argv[4])
random.seed(seed); bad_c = bad_py = 0; t = time.time()
for i in range(n):
    p = x0 + random.randrange(10**6); h = random.randrange(1, hmax + 1)
    out = subprocess.run(['./winpar', 'win', str(p), str(h)], capture_output=True, text=True).stdout
    c = int(re.search(r'mod 2 = (\d)', out).group(1)); ops = int(re.search(r'ops=(\d+)', out).group(1))
    py = window_pp_parity(p, h); ref = pp_direct(p, h) & 1
    if c != ref: bad_c += 1; print("C MISMATCH", p, h, c, ref, flush=True)
    if py != ref: bad_py += 1; print("PY MISMATCH", p, h, py, ref, flush=True)
print(f"x0={x0:g} windows={n} hmax={hmax} C_wrong={bad_c} PY_wrong={bad_py} time={time.time()-t:.0f}s", flush=True)
