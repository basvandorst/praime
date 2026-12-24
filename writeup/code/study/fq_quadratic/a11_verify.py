import sys; sys.path.insert(0, '.')
import m2_check as M
bad = 0
for q in [3, 7, 11, 13, 17, 19, 23]:
    br = M.A11(q)
    for ab in M.polys:
        if br[ab] != M.A11_closed(*ab, q): bad += 1; print('MISMATCH', ab, q, br[ab], M.A11_closed(*ab, q))
    print('q =', q, 'checked', len(M.polys), 'systems', flush=True)
print('A11 closed form vs brute force: mismatches =', bad)
