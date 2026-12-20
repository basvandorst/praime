import sys, math
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import *
zs = [int(x) for x in sys.argv[1].split(",")]
models = {z: parse_model(f"{BASE}/data/model_z{z}.txt") for z in zs}
Ls = sorted(models[zs[0]])
for q, key in [(3, (1, 1)), (4, (1, 1)), (5, (1, 1)), (5, (1, 4)), (5, (4, 1)), (7, (1, 1)), (8, (1, 5))]:
    for L in Ls:
        vals = []
        for z in zs:
            if q in models[z][L]["P"]:
                vals.append(deltas(models[z][L]["P"][q], q)[0][key])
        print(q, key, f"L={L:.2f}", " ".join(f"{v:+.6f}" for v in vals), "  LOS1", f"{los1(q, L)[key]:+.6f}")
