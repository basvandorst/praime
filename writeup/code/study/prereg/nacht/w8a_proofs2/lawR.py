import sys, random
sys.dont_write_bytecode = True
from f2 import *

def phi_table(c):
    a, b = split_ab(c)
    k = deg(b)
    if k <= 0:
        return b, {0: 0}
    b4 = mul(mul(b, b), mul(b, b))
    c2, c3 = hasse(c, 2), hasse(c, 3)
    num = mod(mul(8, mul(c2, mul(c2, c2) ^ mul(mul(b, b), c3))), b4)
    tab = {}
    for r in range(1 << k):
        x = mod(mul(mul(r, r), mul(r, r)) ^ c, b4)
        iv = inv(x, b4)
        if iv is None:
            tab[r] = None
            continue
        tab[r] = (mulmod(num, iv, b4) >> (4 * k - 1)) & 1
    return b, tab

def run(cs, ms, label):
    tot = bad = bad_in = 0
    cond_fail_cells = 0
    for c in cs:
        b, tab = phi_table(c)
        k = max(deg(b), 0)
        n = deg(c)
        for m in ms:
            if 4 * m <= n:
                continue
            cond = 4 * m + 4 * k >= 3 * n - 1
            cellbad = 0
            for low in range(1 << m):
                h = (1 << m) | low
                f = mul(mul(h, h), mul(h, h)) ^ c
                r = mod(h, b) if k > 0 else 0
                mv = mu(f)
                if tab[r] is None:
                    if mv != 0:
                        bad += 1
                    continue
                tot += 1
                pred = (-1) ** m * (-1) ** tab[r]
                if mv != pred:
                    cellbad += 1
            if cellbad:
                if cond:
                    bad_in += cellbad
                else:
                    cond_fail_cells += 1
            bad += cellbad
    print(label, 'squarefree values', tot, 'mismatches', bad, 'mismatches where condition holds', bad_in,
          'cells outside condition with mismatches', cond_fail_cells)

def main():
    cs7 = [c for c in range(2, 256) if split_ab(c)[1] != 0]
    run(cs7, range(1, 11), 'deg c <= 7, m = 1..10:')
    random.seed(5)
    cs9 = random.sample(range(512, 1024), 80)
    run(cs9, range(3, 10), 'deg c = 9 (80 random), m = 3..9:')
    cs11 = random.sample(range(2048, 4096), 30)
    run(cs11, range(3, 9), 'deg c = 11 (30 random), m = 3..8:')

if __name__ == "__main__":
    main()
