"""P8: held out, run only after the verdict was hashed. Random Y near 10^11, seed 827341."""
import json, math, random, sys
sys.path.insert(0, ".")
from sets import run
rnd = random.Random(827341)
rnd.randrange(10**9, 10**10)          # consume the draw used in the main batch
Y = rnd.randrange(10**11, 10**12)     # a scale absent from the main batch
r = run(Y, "heldout %d" % Y, npieces=20)
json.dump(r, open("heldout.json", "w"), indent=1)
for key in ("e1", "eM"):
    ps = [p for p in r[key] if p["l"] >= 20]
    tl = sum(p["l"] for p in ps); tF = sum(p["F"] for p in ps)
    tS = sum(p["S"] for p in ps); tFnS = sum(p["FnotS"] for p in ps)
    mj = max(p["maxjump"] for p in r[key]); nj = min(p["minjump"] for p in r[key])
    print("%s %-3s pieces=%2d sum_l=%7d |F|/l=%.4f |S|=%5d |F|=%6d |F\\S|=%d jumps[%d,%d]"
          % (r["label"], key, len(ps), tl, tF/tl if tl else 0, tS, tF, tFnS, nj, mj))
    if key == "eM": print("   |F|/|S| = %.4f" % (tF/tS if tS else 0))
