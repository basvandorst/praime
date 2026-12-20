import json, math
X20 = "/home/bas/tien-experimenten/nacht/x20_consecutive"
X21 = "/home/bas/tien-experimenten/nacht/x21_consec2"
keyed = lambda d: {tuple(int(x) for x in k.split(",")): v for k, v in d.items()}
rms = lambda a, b: math.sqrt(sum((a[k] - b[k]) ** 2 for k in b) / len(b))
def dot(a, b, c):
    num = sum((a[k] - b[k]) * (c[k] - b[k]) for k in b)
    den = sum((c[k] - b[k]) ** 2 for k in b)
    return num / den
print("share of the HLc-LOS1 shift carried by PAIRinf-LOS1 (projection) and by HLc-PAIRinf; diag means")
def show(w, q, W2):
    L1, PA, H = keyed(W2["LOS1"]), keyed(W2["PAIRinf"]), keyed(W2["HLc"])
    f_pair = dot(PA, L1, H)
    diag = [k for k in H if k[0] == k[1]]
    m = lambda d: sum(d[k] for k in diag) / len(diag)
    print(f"{w:5s} q={q:2s} |HLc-LOS1|={rms(H, L1):.5f} |PAIRinf-LOS1|={rms(PA, L1):.5f} |HLc-PAIRinf|={rms(H, PA):.5f} pair-share={f_pair:.2f} diag: LOS1 {m(L1):+.5f} PAIRinf {m(PA):+.5f} HLc {m(H):+.5f}")
P = json.load(open(f"{X20}/PREDICTIONS_x20.json"))
for w in ("1e13", "1e15", "1e17"):
    for q, W2 in P[w]["P"].items():
        show(w, q, W2)
P = json.load(open(f"{X21}/PREDICTIONS_x21.json"))
for w in ("1e19",):
    for q, W2 in P["windows"][w]["P"].items():
        show(w, q, W2)
print("sign disagreements with data")
import sys
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x22_consec_paper")
from check_x22 import read_counts, delta
P20 = json.load(open(f"{X20}/PREDICTIONS_x20.json"))
P21 = json.load(open(f"{X21}/PREDICTIONS_x21.json"))["windows"]
for src, P, base in ((20, P20, X20), (21, P21, X21)):
    for w, W in P.items():
        b = read_counts(f"{base}/data/blind_{w}.txt")[-1]
        for q, W2 in W["P"].items():
            dD, n = delta(b["P"][int(q)], int(q))
            wrong = {m: sum(1 for k in dD if (dD[k] > 0) != (keyed(W2[m])[k] > 0)) for m in ("LOS1", "PAIRinf", "HLc")}
            if any(wrong.values()):
                print(f"  X{src} {w} q={q} cells={len(dD)} wrong sign: {wrong}")
