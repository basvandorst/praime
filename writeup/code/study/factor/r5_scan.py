import random
import harvey
harvey.ORIENT = True
rng = random.Random(21)
for D in (18, 22):
    Ns = [harvey.make_N(D, 'balanced', rng) for _ in range(3)] + [harvey.make_N(D, 'unbal', rng) for _ in range(3)]
    best = None
    for cr in (0.25, 0.4, 0.6, 1.0):
        for cm in (1, 1.5, 2, 3):
            tot = 0; ok = True
            for N in Ns:
                p, how, c = harvey.factor_harvey(N, c=cr, cm=cm)
                ok &= p is not None and N % p == 0
                tot += (c['baby'] + c['giant'] + c['pairs'] + c['strassen_points']) / N ** 0.2
            v = tot / len(Ns)
            print(f'{D} digits cr={cr:<4} cm={cm:<4} elements/N^0.2 {v:6.2f} {"OK" if ok else "FAIL"}', flush=True)
            if ok and (best is None or v < best[0]): best = (v, cr, cm)
    print(f'--> {D} digits best {best}')
