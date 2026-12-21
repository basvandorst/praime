import sys; sys.path.insert(0, '/home/bas/siqs')
from regev_mps_probe import regev_mps_probe
from math import gcd
def order_of_group(N, primes):
    # grootte van de ondergroep <2,3,5,7> in (Z/N)^*: brute force (N klein)
    seen = {1}; frontier = [1]
    while frontier:
        nxt = []
        for x in frontier:
            for b in primes:
                y = (x*b) % N
                if y not in seen: seen.add(y); nxt.append(y)
        frontier = nxt
    return len(seen)
print(f"{'N':>5s} {'D':>3s} {'box=D^4':>8s} {'|<b>|':>6s} {'verw.|L|':>8s} {'|Lambda|':>8s} {'max_chi':>7s} {'chi_ex':>6s} {'chi_90':>6s} {'S_vN':>6s} {'log2(max)':>9s} {'piek':>6s}")
for N in (143, 323, 899, 3599):
    g = order_of_group(N, (2,3,5,7))
    for D in (8, 16, 32, 64):
        if D**2 > 4096: break
        r = regev_mps_probe(N, (2,3,5,7), D)
        nnz, side, cx, c50, c90, ent, pk = r
        import math
        print(f"{N:5d} {D:3d} {D**4:8d} {g:6d} {D**4/g:8.1f} {nnz:8d} {side:7d} {cx:6d} {c90:6d} {ent:6.2f} {math.log2(side):9.1f} {pk:6.3f}")
