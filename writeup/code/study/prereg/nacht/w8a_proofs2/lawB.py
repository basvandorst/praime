import sys
sys.dont_write_bytecode = True
from f2 import *
from lawR import phi_table

for e, ms in ((2, range(2, 7)), (3, range(2, 6)), (4, range(2, 5))):
    tot = bad = 0
    for c in [c for c in range(2, 256) if split_ab(c)[1] != 0]:
        b, tab = phi_table(c)
        k = max(deg(b), 0)
        n = deg(c)
        for m in ms:
            M = e * m
            if 4 * M <= n or 4 * M + 4 * k < 3 * n - 1:
                continue
            for low in range(1 << m):
                h = (1 << m) | low
                H = 1
                for _ in range(e):
                    H = mul(H, h)
                f = mul(mul(H, H), mul(H, H)) ^ c
                r = mod(H, b) if k > 0 else 0
                if tab[r] is None:
                    if mu(f) != 0:
                        bad += 1
                    continue
                tot += 1
                if mu(f) != (-1) ** (M + tab[r]):
                    bad += 1
    print('X^%d + c, deg c <= 7: values' % (4 * e), tot, 'mismatches', bad)
