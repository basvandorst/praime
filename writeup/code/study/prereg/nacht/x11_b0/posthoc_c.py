import json
from gfq import Field

fields = {2: Field(1), 4: Field(2), 8: Field(3)}
stats = {}
for line in open("results_claim1.jsonl"):
    row = json.loads(line)
    if row["cls"] != 3:
        continue
    F = fields[row["q"]]
    L = F.from_coeffs(row["L"])
    R = F.from_coeffs(row["R"])
    F0 = F.monic(F.add(F.mono(1, 0), F.mul(F.mono(1, 1), F.sq(R))))
    c = F.coef(F0, 0)
    lam_L = F.lam(L)
    lam_Lc = F.lam(F.add(L, F.mono(c, 0)))
    k = row["q"]
    s = stats.setdefault(k, [0, 0, 0, 0])
    s[0] += 1
    s[1] += row["chi_b0"] == lam_Lc
    s[2] += lam_L != lam_Lc
    s[3] += (row["chi_b0"] != lam_L) == (lam_L != lam_Lc)
for k, s in sorted(stats.items()):
    print("q", k, "n", s[0], "eps(F0)=lambda(L+s(F0))", s[1], "b1-visible (lambda(L)!=lambda(L+s(F0)))", s[2], "mismatches explained", s[3])
