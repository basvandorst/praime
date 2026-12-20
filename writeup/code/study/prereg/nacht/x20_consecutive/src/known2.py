import sys, math, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import *
from corr import pair_deltas, corrected
from known_compare_lib import windows

z = int(sys.argv[1])
models = {z: parse_model(f"{BASE}/data/model_z{z}.txt")}
rows = []
for label, y, w in windows():
    L = round(math.log(y), 6)
    Lk = min(models[z], key=lambda k: abs(k - L))
    for q in [3, 4, 5, 7, 8]:
        dD, n = deltas(w["P"][q], q)
        sig = math.sqrt(phi(q) ** 2 / n)
        dL = los1(q, L)
        dP = pair_deltas("inf", q, L)
        dS = deltas(models[z][Lk]["P"][q], q)[0]
        dC = corrected([z], models, q, Lk)[z][0]
        diag = [k for k in dD if k[0] == k[1]]
        md = lambda d: sum(d[k] for k in diag) / len(diag)
        print(f"{label:15s} q={q} L={L:6.2f} sig={sig:.1e} rmsbias={rms({k:0 for k in dD}, dD):.4f} | rms err: LOS1={rms(dL,dD):.5f} PAIRinf={rms(dP,dD):.5f} SIEVE{z}={rms(dS,dD):.5f} HLc={rms(dC,dD):.5f} | diag mean: data={md(dD):+.5f} LOS1={md(dL):+.5f} PAIR={md(dP):+.5f} HLc={md(dC):+.5f}")
