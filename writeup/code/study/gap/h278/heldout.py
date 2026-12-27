import sys, os, json, random; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import product
from walshref import run
SEED = 20261227
rnd = random.Random(SEED)
ys94 = [tuple(rnd.randrange(9) for _ in range(4)) for _ in range(200)]
out = [run(3, 2, 4, ys=ys94, tag="heldout_q9_n4_seed%d" % SEED),
       run(13, 1, 3, tag="heldout_q13_n3_exhaustive")]
json.dump(out, open("heldout.json", "w"), indent=1)
