import random, sys
seed, nlo, nhi, per, w = map(int, sys.argv[1:6])
rng = random.Random(seed)
for n in range(nlo, nhi + 1):
    for _ in range(per):
        mids = sorted(rng.sample(range(1, n), w - 2), reverse=True)
        print(n, ' '.join(map(str, mids)), 0)
