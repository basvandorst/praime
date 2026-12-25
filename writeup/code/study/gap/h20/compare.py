"""Part 3 measurement: the band shell rows of (p, p+h] by (a) two hull walks (lattice), (b) Pollard-Strassen
factorisation of each window number, (c) CRT-batched Pollard-Strassen; all three checked against brute force."""
import sys, time, json
from math import isqrt
import gmpy2
from hull import Stat, hull_count, hyperbola
import ps

def run(x0, h, do_batch=True):
    p = int(gmpy2.next_prime(x0)); A = isqrt(p + h); z = int(round(p ** 0.41))
    out = dict(x0=x0, p=p, h=h, z=z, A=A)
    # brute force
    t0 = time.time(); brute = [a for a in range(z + 1, A + 1) if 1 <= (-p) % a <= h]; out["brute_s"] = round(time.time() - t0, 2)
    out["shell"] = len(brute)
    # (a) hull
    Stat.ops = 0; t0 = time.time()
    f1 = hyperbola(p + h); f0 = hyperbola(p)
    cnt = hull_count(z + 1, A, *f1) - hull_count(z + 1, A, *f0)
    out["hull_s"] = round(time.time() - t0, 2); out["hull_ops"] = Stat.ops; out["hull_ok"] = (cnt == len(brute))
    # (b) PS per number
    ps.Cnt.kmul = 0; ps.Cnt.kbits = 0; t0 = time.time()
    found = ps.band_shell_per_number(p, h, z, A)
    out["ps_s"] = round(time.time() - t0, 2); out["ps_kmul"] = ps.Cnt.kmul; out["ps_Mbits"] = round(ps.Cnt.kbits / 1e6, 1)
    rows = sorted(a for t in found for a in found[t])
    out["ps_ok"] = (rows == brute)
    out["M"] = isqrt(isqrt(p + h)) + 1
    # (c) batched
    if do_batch:
        ps.Cnt.kmul = 0; ps.Cnt.kbits = 0; t0 = time.time()
        fb = ps.band_shell_batched(p, h, z, A)
        out["batch_s"] = round(time.time() - t0, 2); out["batch_kmul"] = ps.Cnt.kmul; out["batch_Mbits"] = round(ps.Cnt.kbits / 1e6, 1)
        rows = sorted(a for t in fb for a in fb[t]); out["batch_ok"] = (rows == brute)
    print(json.dumps(out)); sys.stdout.flush()

if __name__ == "__main__":
    xs = [int(float(s)) for s in sys.argv[1].split(",")]; hs = [int(s) for s in sys.argv[2].split(",")]
    do_batch = len(sys.argv) < 4 or sys.argv[3] != "nobatch"
    for x0 in xs:
        for h in hs: run(x0, h, do_batch)
