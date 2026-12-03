import random, sys
from harvey import factor_harvey, make_N
rng = random.Random(7)
for D in (16, 20):
    Ns = [make_N(D, 'balanced', rng) for _ in range(3)] + [make_N(D, 'unbal', rng) for _ in range(3)]
    print(f'--- {D} digits: mean elements / N^(1/5), Harvey part only (Strassen part separately)')
    for cr in (0.25, 0.5, 1.0):
        for cm in (0.5, 1, 2, 4):
            tot = st = 0; ok = True
            for N in Ns:
                p, how, c = factor_harvey(N, c=cr, cm=cm)
                ok &= p is not None and N % p == 0
                tot += (c['baby'] + c['giant'] + c['pairs']) / N ** 0.2
                st += c['strassen_points'] / N ** 0.2
            print(f'  cr={cr:<5} cm={cm:<4} harvey {tot/len(Ns):6.2f}  strassen {st/len(Ns):5.2f}  sum {(tot+st)/len(Ns):6.2f}  {"OK" if ok else "FAIL"}', flush=True)
