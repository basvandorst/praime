import random, sys
seed, ng, nmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = random.Random(seed)
gs = []
while len(gs) < ng:
    d = rng.randint(3, 12)
    ex = sorted(set([0, d] + [e for e in range(1, d) if rng.random() < 0.4]), reverse=True)
    if len(ex) % 2: continue
    gs.append(ex)
for gi, ex in enumerate(gs):
    for n in range(ex[0] + 1, nmax + 1):
        print(n, ' '.join(map(str, ex)))
