import json, math
from math import gcd
X21 = "/home/bas/tien-experimenten/nacht/x21_consec2"
P = json.load(open(f"{X21}/PREDICTIONS_x21.json"))
pj = {z: json.load(open(f"{X21}/data/pair_z{z}.json")) for z in ("23", "71", "113", "inf")}
keyed = lambda d: {tuple(int(x) for x in k.split(",")): v for k, v in d.items()}
def delta(t, q):
    f = sum(1 for a in range(q) if gcd(a, q) == 1)
    tot = sum(t.values())
    return {k: f * f * v / tot - 1 for k, v in t.items()}
rms = lambda a, b: math.sqrt(sum((a[k] - b[k]) ** 2 for k in b) / len(b))
for w, W in P["windows"].items():
    for qs, W2 in W["P"].items():
        q = qs
        if q not in pj["23"]:
            continue
        L = min(pj["23"][q], key=lambda k: abs(float(k) - math.log(float(w))))
        d = {z: delta(keyed(pj[z][q][L]), int(q)) for z in pj}
        H, H71, H23, S = (keyed(W2[k]) for k in ("HLc", "HLc71", "HLc23", "SIEVE113"))
        print(f"{w} q={q} Lpair={float(L):.3f} |HLc71-HLc113|={rms(H71, H):.1e} |PAIR113-PAIR71|={rms(d['113'], d['71']):.1e} |HLc23-HLc113|={rms(H23, H):.1e} |PAIR113-PAIR23|={rms(d['113'], d['23']):.1e} |tail term PAIRinf-PAIR113|={rms(d['inf'], d['113']):.1e}")
