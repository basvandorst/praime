import random, sys
from rule import rule_parity
seed, nlo, nhi, per = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = random.Random(seed)
out = []
for n in range(nlo, nhi + 1):
    if n % 4 == 2: continue
    for w in (3, 5, 7, 9, 11, 13):
        m = w - 2
        for _ in range(per):
            if n % 2:
                pool = [e for e in range(1, n) if e % 4 in (0, n % 4)]
            else:
                j = rng.choice((1, 3))
                pool = [e for e in range(1, n) if e % 4 in (0, j)]
            if len(pool) < m: continue
            mids = rng.sample(pool, m)
            if rule_parity(n, mids) is None: continue
            print(n, ' '.join(map(str, sorted(mids, reverse=True))), 0)
