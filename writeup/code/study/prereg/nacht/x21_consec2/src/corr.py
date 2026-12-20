import sys, math, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import *

def pair_deltas(z, q, L):
    d = json.load(open(f"{BASE}/data/pair_z{z}.json"))[str(q)]
    key = min(d, key=lambda k: abs(float(k) - L))
    t = {tuple(int(x) for x in k.split(",")): v for k, v in d[key].items()}
    return deltas(t, q)[0]

def corrected(zs_model, model_src, q, L):
    out = {}
    for z in zs_model:
        m = model_src[z][round(L, 6)]["P"].get(q)
        if m is None:
            continue
        dS = deltas(m, q)[0]
        pz = pair_deltas(z, q, L)
        pi = pair_deltas("inf", q, L)
        out[z] = {k: dS[k] + pi[k] - pz[k] for k in dS}, dS, pz, pi
    return out

if __name__ == "__main__":
    zs = [int(x) for x in sys.argv[1].split(",")]
    models = {z: parse_model(f"{BASE}/data/model_z{z}.txt") for z in zs}
    for q, key in [(3, (1, 1)), (4, (1, 1)), (5, (1, 1)), (5, (1, 4)), (5, (4, 1)), (7, (1, 1)), (8, (1, 5))]:
        for L in sorted(models[zs[0]]):
            c = corrected(zs, models, q, L)
            s = f"q={q} {key} L={L:.2f} "
            s += " sieve:" + " ".join(f"{c[z][1][key]:+.5f}" for z in c)
            s += " pair:" + " ".join(f"{c[z][2][key]:+.5f}" for z in c) + f" pairinf:{c[zs[0]][3][key]:+.5f}"
            s += " corr:" + " ".join(f"{c[z][0][key]:+.5f}" for z in c)
            print(s)
