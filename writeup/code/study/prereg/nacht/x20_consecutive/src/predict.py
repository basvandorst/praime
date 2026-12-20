import sys, math, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import *
from corr import pair_deltas, corrected

WINS = [(13, 1e13), (14, 1e14), (15, 1e15), (16, 1e16), (17, 1e17)]
LEN = 4e10
z = 23
models = {zz: parse_model(f"{BASE}/data/model_z{zz}.txt") for zz in (19, 23)}
pred = {}
for k, X in WINS:
    y = X + LEN / 2
    L = round(math.log(y), 6)
    Lk = min(models[z], key=lambda t: abs(t - L))
    N = LEN / L
    W = {"X": X, "L": L, "expected_pairs": N, "P": {}, "T": {}}
    for q in [3, 4, 5, 7, 8]:
        dL = los1(q, L)
        dP = pair_deltas("inf", q, L)
        dC = corrected([z], models, q, Lk)[z][0]
        dC19 = corrected([19], models, q, Lk)[19][0]
        sig = phi(q) / math.sqrt(N)
        W["P"][q] = {"sigma_cell": sig, "LOS1": {f"{a},{b}": v for (a, b), v in dL.items()}, "PAIRinf": {f"{a},{b}": v for (a, b), v in dP.items()}, "HLc": {f"{a},{b}": v for (a, b), v in dC.items()},
                     "sep_HLc_LOS1": rms(dL, dC), "sep_HLc_null": rms({kk: 0 for kk in dC}, dC), "sep_HLc_PAIR": rms(dP, dC), "zdrift_19_23": rms(dC19, dC)}
        print(f"1e{k} L={L:.3f} q={q} sig={sig:.1e} |HLc-null|={W['P'][q]['sep_HLc_null']:.5f} |HLc-LOS1|={W['P'][q]['sep_HLc_LOS1']:.5f} |HLc-PAIR|={W['P'][q]['sep_HLc_PAIR']:.5f} zdrift={W['P'][q]['zdrift_19_23']:.5f}")
    for q in [3, 4, 5]:
        dS = deltas(models[z][Lk]["T"][q], q, 3)[0]
        dS19 = deltas(models[19][Lk]["T"][q], q, 3)[0]
        dLt = los_triple(q, L)
        W["T"][q] = {"SIEVE23": {",".join(map(str, kk)): v for kk, v in dS.items()}, "LOS1": {",".join(map(str, kk)): v for kk, v in dLt.items()}, "sep_S_LOS1": rms(dLt, dS), "zdrift_19_23": rms(dS19, dS), "sigma_cell": phi(q) ** 1.5 / math.sqrt(N)}
        print(f"   T q={q} |S23-LOS1|={W['T'][q]['sep_S_LOS1']:.5f} zdrift={W['T'][q]['zdrift_19_23']:.5f}")
    pred[f"1e{k}"] = W
json.dump(pred, open(f"{BASE}/PREDICTIONS_x20.json", "w"), indent=1)
