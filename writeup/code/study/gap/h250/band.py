"""C7: band divisors of the integers in (Y-H, Y+H), counted by the dual sum
   sum_{z<x<=A} #{multiples of x in the window}  (exact integers, no factoring)."""
import json, math, random
def band_total(Y, H, z, A):
    lo, hi = Y - H, Y + H
    t = 0
    for x in range(z + 1, A + 1):
        t += hi // x - (lo - 1) // x
    return t
out = {}
for Y0 in (10**8, 10**10, 10**12):
    rnd = random.Random(13); rows = []
    for _ in range(5):
        Y = rnd.randrange(Y0, 2*Y0); A = math.isqrt(Y)
        z = round(Y ** (1/3)); M = 100; H = round(A / M)
        tot = band_total(Y, H, z, A)
        rows.append({"Y": Y, "H": H, "nint": 2*H+1, "total": tot,
                     "pred": (2*H+1) * math.log(A / z), "ratio": tot / ((2*H+1) * math.log(A/z))})
    out[str(Y0)] = rows
    r = sum(x["ratio"] for x in rows)/len(rows)
    print("Y=1e%-3d  H=%6d  mean total=%9.0f  pred=%9.0f  ratio=%.4f"
          % (len(str(Y0))-1, rows[0]["H"], sum(x["total"] for x in rows)/5,
             sum(x["pred"] for x in rows)/5, r))
json.dump(out, open("band.json","w"))
