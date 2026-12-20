import sys, math
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import *

def windows():
    d = parse_pairs(f"{BASE}/data/known_0_1e9_b1e8.txt")
    byb = {x["boundary"]: x for x in d}
    yield "[1e8,2e8]", 1.5e8, diff(byb[200000000], byb[100000000])
    yield "[5e8,6e8]", 5.5e8, diff(byb[600000000], byb[500000000])
    d = parse_pairs(f"{BASE}/data/known_0_1e10.txt")
    byb = {x["boundary"]: x for x in d}
    yield "[1e9,2e9]", 1.5e9, diff(byb[2000000000], byb[1000000000])
    yield "[5e9,6e9]", 5.5e9, diff(byb[6000000000], byb[5000000000])
    yield "[1e11,1.1e11]", 1.05e11, diff(parse_pairs(f"{BASE}/data/known_1e11_w1e10.txt")[-1], None)
    yield "[1e12,1.01e12]", 1.005e12, diff(parse_pairs(f"{BASE}/data/known_1e12_w1e10.txt")[-1], None)

zs = [int(x) for x in sys.argv[1].split(",")]
models = {z: parse_model(f"{BASE}/data/model_z{z}.txt") for z in zs}
for label, y, w in windows():
    L = math.log(y)
    for q in [3, 4, 5, 7, 8]:
        line = f"{label:15s} q={q} L={L:.3f} N={w['pairs']:.3e} "
        dD, n = deltas(w["P"][q], q)
        dL = los1(q, L)
        sig = math.sqrt(phi(q) ** 2 / n)
        line += f"rms(bias)={rms({k:0 for k in dD}, dD):.5f} sig~{sig:.1e} errLOS1={rms(dL, dD):.5f}"
        for z in zs:
            m = models[z][round(L, 6)]
            if q not in m["P"]:
                continue
            dM, _ = deltas(m["P"][q], q)
            line += f" errM{z}={rms(dM, dD):.5f}"
        print(line)
    for q in [3, 4, 5]:
        dD, n = deltas(w["T"][q], q, 3)
        dL = los_triple(q, L)
        line = f"{label:15s} T q={q} rms(bias)={rms({k:0 for k in dD}, dD):.5f} errLOS1={rms(dL, dD):.5f}"
        for z in zs:
            m = models[z][round(L, 6)]
            if q not in m["T"]:
                continue
            dM, _ = deltas(m["T"][q], q, 3)
            line += f" errM{z}={rms(dM, dD):.5f}"
        print(line)
