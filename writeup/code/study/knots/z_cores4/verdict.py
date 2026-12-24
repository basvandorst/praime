# Verdicts of PREDICTION.txt clauses on the fresh cell C: exact_C.json vs model_C_*.json and pred_C.json (training ratios).
import json
ex = json.load(open("exact_C.json")); pred = json.load(open("pred_C.json"))
kn = {"1": "k1mod8", "5": "k5mod8", "pool": "k1mod4"}; pn = {"1": "p1", "5": "p5", "all": "all"}
cl5 = [("1", "1"), ("5", "1"), ("1", "5"), ("5", "5"), ("pool", "all")]
def E(kc, pc, C): return ex["%s_%s_%s" % (kn[kc], pn[pc], "all" if C == "all" else "C<=%d" % C)]
def M(kc, pc, C): return json.load(open("model_C_k%s_p%s.json" % (kc, pc)))["C<=%d" % C]
tally = {}
def rec(name, ok): tally[name] = tally.get(name, [0, 0]); tally[name][0] += ok; tally[name][1] += 1
print("(A) pure model R4_C, small cores: class C | exact (se_k) | model | dev %")
worstA = 0
for kc, pc in cl5:
    for C in [1, 2, 3, 5, 10]:
        e = E(kc, pc, C); m = M(kc, pc, C); dev = abs(e[2] - m[2]); tol = max(0.12 * abs(m[2]), 2 * e[4], 0.005)
        ok = dev <= tol; rec("A", ok); worstA = max(worstA, dev / abs(m[2]) if abs(m[2]) > 0.01 else 0)
        print("  (%s,%s) C<=%-3d  %+8.4f (%.4f)  %+8.4f  %5.1f%%  %s" % (kc, pc, C, e[2], e[4], m[2], 100 * dev / abs(m[2]) if abs(m[2]) > 1e-9 else 0, "ok" if ok else "FAIL"))
print("  worst relative deviation (|model| > 0.01): %.1f %%" % (100 * worstA))
print("(B) pure model V_C, small cores:")
for kc, pc in cl5:
    for C in [1, 2, 3, 5, 10]:
        e = E(kc, pc, C); m = M(kc, pc, C); dev = abs(e[0] - m[0]); ok = dev <= 0.10 * abs(m[0]); rec("B", ok)
        print("  (%s,%s) C<=%-3d  %+8.4f (%.4f)  %+8.4f  %5.1f%%  %s" % (kc, pc, C, e[0], e[1], m[0], 100 * dev / abs(m[0]), "ok" if ok else "FAIL"))
print("(C) ratio transfer R4_C at C = 30, 100, 210: exact (se_k) | pred = rho_A x model_C | model_C | dev %")
for kc, pc in cl5:
    for C in [30, 100, 210]:
        e = E(kc, pc, C); p = pred["%s_%s_%d" % (kc, pc, C)]; pr = p[3]
        if abs(pr) < 0.05: print("  (%s,%s) C<=%-3d  skipped (|pred| < 0.05): exact %+.4f pred %+.4f" % (kc, pc, C, e[2], pr)); continue
        dev = abs(e[2] - pr); ok = dev <= max(0.20 * abs(pr), 2 * e[4]); rec("C", ok)
        print("  (%s,%s) C<=%-3d  %+8.4f (%.4f)  %+8.4f  %+8.4f  %5.1f%%  %s" % (kc, pc, C, e[2], e[4], pr, p[2], 100 * dev / abs(pr), "ok" if ok else "FAIL"))
print("(D) full column R4: exact (se_boot, se_k) | pred | dev")
full = {}
for kc, pc in [("1", "1"), ("5", "1"), ("1", "5"), ("5", "5"), ("pool", "1"), ("pool", "5"), ("pool", "all")]:
    e = E(kc, pc, "all"); pr = pred["%s_%s_full" % (kc, pc)][0]; full[(kc, pc)] = e[2]
    dev = abs(e[2] - pr); ok = dev <= 2 * e[3] + max(0.25 * abs(pr), 0.05); rec("D", ok)
    print("  (%s,%s)  %+8.4f (%.4f, %.4f)  pred %+8.4f  dev %.4f  %s   [exact V %+.4f, pred V %+.4f]" % (kc, pc, e[2], e[3], e[4], pr, dev, "ok" if ok else "FAIL", e[0], pred["%s_%s_full" % (kc, pc)][2]))
order = full[("1", "1")] > full[("5", "1")] > full[("1", "5")] > full[("5", "5")]
rec("D", order); print("  class order (1,1) > (5,1) > (1,5) > (5,5):", "ok" if order else "FAIL")
print("(E) ratios R4_full / R4_mod(210): (1,1) %.4f [reg. 0.015-0.07]; (5,1) %.4f [reg. 0.15-0.45]; pooled all %.4f" % (
    full[("1", "1")] / M("1", "1", 210)[2], full[("5", "1")] / M("5", "1", 210)[2], full[("pool", "all")] / M("pool", "all", 210)[2]))
r11 = full[("1", "1")] / M("1", "1", 210)[2]; r51 = full[("5", "1")] / M("5", "1", 210)[2]
rec("E", 0.015 <= r11 <= 0.07); rec("E", 0.15 <= r51 <= 0.45)
print("    second-order ratios V_full/V_mod(210): (1,1) %.3f, (5,1) %.3f, pooled %.3f" % (E("1", "1", "all")[0] / M("1", "1", 210)[0], E("5", "1", "all")[0] / M("5", "1", 210)[0], E("pool", "all", "all")[0] / M("pool", "all", 210)[0]))
print("(F) divergence: R4_C monotone from 30 to 210 and > 5x full at 210")
for kc, pc in [("1", "1"), ("5", "1"), ("1", "5"), ("pool", "all")]:
    seq = [E(kc, pc, C)[2] for C in [30, 50, 70, 100, 150, 210]]; mono = all(seq[i] < seq[i + 1] for i in range(len(seq) - 1)); rec("F", mono)
    print("  (%s,%s) R4_C: %s  monotone: %s" % (kc, pc, " ".join("%+.3f" % s for s in seq), mono))
for kc, pc in [("1", "1"), ("pool", "all")]:
    ok = E(kc, pc, 210)[2] > 5 * abs(E(kc, pc, "all")[2]); rec("F", ok); print("  (%s,%s) R4_210 / |R4_full| = %.1f  %s" % (kc, pc, E(kc, pc, 210)[2] / abs(E(kc, pc, "all")[2]), "ok" if ok else "FAIL"))
print("TALLY:", {k: "%d/%d" % tuple(v) for k, v in tally.items()}, "total %d/%d" % (sum(v[0] for v in tally.values()), sum(v[1] for v in tally.values())))
