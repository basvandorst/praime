import sys
sys.dont_write_bytecode = True
from f2 import *
from lawR import phi_table

tot = bad = 0
rho_nonzero_in_cond = 0
for c in [c for c in range(2, 256) if split_ab(c)[1] != 0]:
    b, tab = phi_table(c)
    k = max(deg(b), 0)
    n = deg(c)
    c2, c3, c4 = hasse(c, 2), hasse(c, 3), hasse(c, 4)
    b2 = mul(b, b)
    b4 = mul(b2, b2)
    nfull = mul(8, mul(mul(c2, c2), c2) ^ mul(mul(b2, c2), c3) ^ mul(b4, c4))
    for m in range(1, 8):
        if 4 * m <= n:
            continue
        for low in range(1 << m):
            h = (1 << m) | low
            f = mul(mul(h, h), mul(h, h)) ^ c
            r = mod(h, b) if k > 0 else 0
            if tab[r] is None:
                continue
            Q = mul(b4, f)
            rho = (mod(nfull, Q) >> (deg(Q) - 1)) & 1
            if rho and 4 * m + 4 * k >= 3 * n - 1:
                rho_nonzero_in_cond += 1
            tot += 1
            if mu(f) != (-1) ** (m + tab[r] + rho):
                bad += 1
print('full formula incl. residue at infinity: values', tot, 'mismatches', bad, 'rho != 0 inside condition', rho_nonzero_in_cond)
