import random, sys
from rule2 import rule2_parity
seed, nlo, nhi, per = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = random.Random(seed)
for n in range(nlo, nhi + 1):
    if n % 4 != 2: continue
    for w in (3, 5, 7, 9, 11, 13):
        for _ in range(per):
            jr = (-(n // 2)) % 4
            j = rng.choice([e for e in range(1, n) if e % 4 == jr])
            pool = [e for e in range(2, n, 2) if (e > j and (n - e) % 8 == 0) or (e < j and e % 8 == 0)]
            if len(pool) < w - 3: continue
            mids = rng.sample(pool, w - 3) + [j]
            if rule2_parity(n, mids) is None: continue
            print(n, ' '.join(map(str, sorted(set(mids), reverse=True))), 0)
