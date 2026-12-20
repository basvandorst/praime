from f2 import *
for d in range(3, 10):
    lst = set(int(l, 2) for l in open('tb_list_d%d.txt' % d))
    bad = 0; n = 0
    for low in range(0, 1 << d, 2):
        L = low | (1 << d)
        if not deriv2(L): continue
        a = (deriv2(L).bit_length() - 1) // 2
        vals = {}
        for k in range(1, 2 * a + 3):
            for f in range(1 << k):
                F = f | (1 << k)
                FL = compose2(F, L)
                if gcd2(FL, deriv2(FL)) != 1: continue
                vals.setdefault(k, set()).add(lam2(FL) * (lam2(F) if d % 2 else 1))
        tb = all(len(v) == 1 for v in vals.values()) and all(vals[k] == {1} for k in vals if k % 2 == 0)
        n += 1
        bad += tb != (L in lst)
    print('d=%d exhaustive (all squarefree-image F, deg <= 2a+2) vs sampled TB classification: %d disagreements of %d' % (d, bad, n))
