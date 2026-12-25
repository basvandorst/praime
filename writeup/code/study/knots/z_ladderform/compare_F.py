import json
f = json.load(open("pairsum_F.json")); m = json.load(open("meas_F.json"))
c1 = c2 = c3 = c4 = 0; n1 = n2 = n3 = n4 = 0; devs = []; fails = []
for key in f:
    cls = int(key.split("|")[1]); fo = f[key]["own_sm"]; fp = f[key]["own_sm_prime"]; mo = m[key]["own_sm"]; mp = m[key]["own_sm_prime"]
    r31 = (mo[1] / mo[0]) / (fo[1] / fo[0]) - 1; r113 = (mo[2] / mo[0]) / (fo[2] / fo[0]) - 1; rp = (mp / mo[0]) / (fp / fo[0]) - 1
    d = [fo[i] / mo[i] - 1 for i in range(3)] + [fp / mp - 1]
    print(f"{key:7s} meas z=7 {mo[0]:.4f} z=31 {mo[1]:.4f} z=113 {mo[2]:.4f} prime {mp:.4f} (se {m[key]['own_sm_prime_se']:.4f}) | model-meas: " + " ".join(f"{x:+.1%}" for x in d) + f" | ratio dev 31/7 {r31:+.2%} 113/7 {r113:+.2%} prime/7 {rp:+.2%} | P1 {m[key]['P1']:.1f} P5 {m[key]['P5']:.1f}")
    if cls == 1:
        n1 += 2; c1 += (abs(r31) <= 0.01) + (abs(r113) <= 0.01); n2 += 1; c2 += abs(rp) <= 0.01
        n3 += 4; c3 += sum(abs(x) <= 0.025 for x in d); devs += d
        for lab, v in (("31/7", r31), ("113/7", r113), ("prime/7", rp)):
            if abs(v) > 0.02: fails.append((key, lab, v))
    else:
        n4 += 4; c4 += sum(abs(x) <= 0.03 for x in d)
print(f"C1 ladder ratios class 1: {c1}/{n1};  C2 prime/7 ratios: {c2}/{n2};  C3 class-1 absolute within 2.5 %: {c3}/{n3} (mean deviation {sum(devs)/len(devs):+.2%});  C4 class 3 within 3 %: {c4}/{n4}")
print("refutation triggers (ratio > 2 %):", fails)
