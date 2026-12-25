import numpy as np
F = np.load("famp_A.npz"); B = F["B"]; C = F["C"]; H = F["Hm"]; ks = F["ks"]; win = list(F["win"])
CORES = [c for c in range(1, 211) if 210 % c == 0]
k8 = ks % 8; r1 = k8 == 1; r5 = k8 == 5
for wi, name in enumerate(win):
    print(f"== {name}: per family E[count | k=1 mod 8], E[count | k=5 mod 8], ratio r5/r1 ; HL mean ratio")
    s = []
    for fi in range(32):
        c = CORES[fi // 2]; sg = '+' if fi % 2 == 0 else '-'
        a, b = C[r1, wi, fi].mean(), C[r5, wi, fi].mean(); ha, hb = H[r1, wi, fi].mean(), H[r5, wi, fi].mean()
        s.append(f"c{c}{sg}: {a:.2f}/{b:.2f} ({b/a:.3f}; HL {hb/ha:.3f})")
    print("   " + "\n   ".join(s[i] + "   " + s[i+1] for i in range(0, 32, 2)))
    odd = np.array([CORES[i // 2] % 2 == 1 for i in range(32)])
    print(f"   odd cores total r1 {C[r1][:, wi, odd].sum(1).mean():.1f} r5 {C[r5][:, wi, odd].sum(1).mean():.1f}; even cores r1 {C[r1][:, wi, ~odd].sum(1).mean():.1f} r5 {C[r5][:, wi, ~odd].sum(1).mean():.1f}")
