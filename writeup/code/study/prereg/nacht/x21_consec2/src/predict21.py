import sys, math, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x21_consec2/src")
from lib21 import *

C = load_const()
cal = json.load(open(f"{BASE}/data/calib_x20blind_z113.json"))
cP, cT = cal["c_pair"], cal["c_triple"]
MB = parse_model(f"{BASE}/data/modelB_z71_n1e12.txt")
MC = parse_model(f"{BASE}/data/modelC_z71_n3e12.txt")
ME = parse_model(f"{BASE}/data/modelE_z23_n1e12.txt")
MD = parse_model(f"{BASE}/data/modelD_z113_n1e12.txt")
LEN = 1e11
WINS = {"1e18": 10 ** 18, "4e18": 4 * 10 ** 18, "1e19": 10 ** 19}
QS = [3, 4, 5, 7, 8, 9, 11, 16]
key = lambda d: {",".join(map(str, k)): v for k, v in d.items()}
pred = {"model": "PRIMARY HLc = SIEVE(z=113, stretch n0=1e12 len 2e9) + PAIR(S_inf) - PAIR(S_113); triples TC = SIEVE_T(113) x (1 + e(a,b) + e(b,c)), e = (1+d_PAIRinf)/(1+d_PAIR113) - 1, renormalised. SECONDARY: same with z=71 (HLc71, TC71)",
        "c_pair": cP, "c_triple": cT, "LEN": LEN, "windows": {}}
lines = []
pr = lines.append
pr("| window | q | L | exp. pairs | sigma_cell | u_model | tol | RMS|HLc| | sep LOS1 | sep PAIRinf | sep HLc23c | sep HLc71 | sep SIEVE113 | LOS1 wrong-sign cells (pred.) |")
pr("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
tl = []
for w, X in WINS.items():
    L = round(math.log(X + LEN / 2), 6)
    N = LEN / L
    W = {"X": X, "L": L, "expected_pairs": N, "P": {}, "T": {}}
    for q in QS:
        H, S = hlc_pairs(MD, 113, q, L)
        H71, _ = hlc_pairs(MB, 71, q, L)
        Hc, _ = hlc_pairs(MC, 71, q, L)
        He, _ = hlc_pairs(ME, 23, q, L)
        dL = los1(C, q, L)
        dP = pairinf(q, L)
        sig = phi(q) / math.sqrt(N)
        u_samp = rms(Hc, H71)
        u_z = rms(H71, H)
        u = math.sqrt(u_samp ** 2 + u_z ** 2)
        tol = 3 * math.sqrt(sig ** 2 + (cP * phi(q)) ** 2 + u ** 2)
        wrong = sum(1 for k in H if (H[k] > 0) != (dL[k] > 0))
        W["P"][q] = {"sigma_cell": sig, "u_sampling": u_samp, "u_zdrift_71_113": u_z, "tol": tol, "HLc": key(H), "LOS1": key(dL), "PAIRinf": key(dP), "SIEVE113": key(S), "HLc23": key(He), "HLc71": key(H71),
                     "sep_LOS1": rms(dL, H), "sep_PAIRinf": rms(dP, H), "sep_null": rms({k: 0 for k in H}, H), "sep_HLc23": rms(He, H), "sep_HLc71": rms(H71, H), "sep_SIEVE113": rms(S, H), "LOS1_wrong_sign_pred": wrong, "cells": len(H)}
        P = W["P"][q]
        pr(f"| {w} | {q} | {L:.3f} | {N:.3g} | {sig:.1e} | {u:.1e} | {tol:.1e} | {P['sep_null']:.4f} | {P['sep_LOS1']/tol:.1f} tol | {P['sep_PAIRinf']/tol:.1f} tol | {P['sep_HLc23']/tol:.2f} tol | {P['sep_HLc71']/tol:.2f} tol | {P['sep_SIEVE113']/tol:.2f} tol | {wrong}/{len(H)} |")
    for q in (3, 4, 5):
        TC, TS = triple_corrected(MD, 113, q, L)
        TC71, _ = triple_corrected(MB, 71, q, L)
        TCc, _ = triple_corrected(MC, 71, q, L)
        mk, tlo, thi = triple_markov_from(ME, MB, q, L)
        dLt = los_triple(C, q, L)
        sig = phi(q) ** 1.5 / math.sqrt(N)
        u = math.sqrt(rms(TCc, TC71) ** 2 + rms(TC71, TC) ** 2)
        tol = 3 * math.sqrt(sig ** 2 + (cT * phi(q) ** 1.5) ** 2 + u ** 2)
        W["T"][q] = {"sigma_cell": sig, "u_model": u, "tol": tol, "TC": key(TC), "TS113": key(TS), "LOS1": key(dLt), "TC71": key(TC71),
                     "sep_LOS1": rms(dLt, TC), "sep_TS113": rms(TS, TC), "sep_TC71": rms(TC71, TC), "markov_check_resid": rms(mk, thi), "markov_check_change": rms(tlo, thi)}
        T = W["T"][q]
        tl.append(f"| {w} | {q} | {sig:.1e} | {u:.1e} | {tol:.1e} | {T['sep_LOS1']/tol:.1f} tol | {T['sep_TS113']/tol:.2f} tol | {T['sep_TC71']/tol:.2f} tol | {T['markov_check_change']:.2e} -> {T['markov_check_resid']:.2e} |")
    pred["windows"][w] = W
pr("")
pr("| window | q (triples) | sigma_cell | u_model | tol | sep LOS1 | sep TS113 (no tail) | sep TC71 | Markov check: z23->z71 change, residual after Markov propagation |")
pr("|---|---|---|---|---|---|---|---|---|")
lines += tl
open(f"{BASE}/data/pred_table.md", "w").write("\n".join(lines) + "\n")
json.dump(pred, open(f"{BASE}/PREDICTIONS_x21.json", "w"), indent=1)
print("\n".join(lines))
