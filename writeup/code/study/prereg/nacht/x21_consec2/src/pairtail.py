import sys, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x21_consec2/src")
from pairmodel import fractions

zarg, out = sys.argv[1], sys.argv[3]
z = None if zarg == "inf" else int(zarg)
Ls = [float(x) for x in sys.argv[2].split(",")]
qs = [int(x) for x in sys.argv[4].split(",")]
res = {}
for q in qs:
    r = fractions(q, z, Ls)
    res[str(q)] = {f"{L:.6f}": {f"{a},{b}": v for (a, b), v in t.items()} for L, t in r.items()}
json.dump(res, open(out, "w"))
