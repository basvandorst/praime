import json, math, sys
from math import gcd, log

X20 = "/home/bas/tien-experimenten/nacht/x20_consecutive"
X21 = "/home/bas/tien-experimenten/nacht/x21_consec2"


def read_counts(path):
    blocks = []
    for line in open(path):
        w = line.split()
        if not w:
            continue
        if w[0] == "B":
            blocks.append({"B": int(w[1]), "primes": int(w[3]), "pairs": int(w[5]), "P": {}, "T": {}})
            continue
        if w[0] in ("P", "T"):
            table = {}
            for item in w[2:]:
                k, v = item.split(":")
                table[tuple(int(x) for x in k.split(","))] = float(v)
            blocks[-1][w[0]][int(w[1])] = table
    return blocks


def units(q):
    return [a for a in range(q) if gcd(a, q) == 1]


def delta(table, q, r=2):
    f = len(units(q))
    keys = [k for k in table if all(gcd(x, q) == 1 for x in k)]
    tot = sum(table[k] for k in keys)
    return {k: f ** r * table[k] / tot - 1 for k in keys}, tot


def rms(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in b) / len(b))


def keyed(d):
    return {tuple(int(x) for x in k.split(",")): v for k, v in d.items()}


def same_digit_share(d5):
    return sum(1 + d5[(a, a)] for a in range(1, 5)) / 16


def los1_q3(L):
    return -(log(L) + log(2 * math.pi / 3)) / (2 * L)


RATIOS = []


def blind_x20():
    P = json.load(open(f"{X20}/PREDICTIONS_x20.json"))
    print("== X20 blind windows, recomputed from data/blind_*.txt and PREDICTIONS_x20.json ==")
    for w, W in P.items():
        b = read_counts(f"{X20}/data/blind_{w}.txt")[-1]
        L = W["L"]
        line = []
        for qs, W2 in W["P"].items():
            q = int(qs)
            dD, n = delta(b["P"][q], q)
            E = {m: rms(keyed(W2[m]), dD) for m in ("LOS1", "PAIRinf", "HLc")}
            RATIOS.append((E["LOS1"] / E["HLc"], E["PAIRinf"] / E["HLc"], E["HLc"] / (len(units(q)) / math.sqrt(n)), w, q))
            line.append(f"q={q} N={n:.0f} sig={len(units(q))/math.sqrt(n):.1e} E_LOS1={E['LOS1']:.5f} E_PAIR={E['PAIRinf']:.5f} E_HLc={E['HLc']:.5f} ratio={E['LOS1']/E['HLc']:.0f}")
            if q == 3:
                line.append(f"   LOS1 q=3 (1,1) closed form {los1_q3(L):+.5f} vs file {W2['LOS1']['1,1']:+.5f}")
            if q == 5:
                d10, n10 = delta(b["P"][10], 10)
                share10 = sum(b["P"][10][(a, a)] for a in (1, 3, 7, 9)) / n10
                line.append(f"   same last digit: data(q=10 table) {share10:.5f} data(q=5) {same_digit_share(dD):.5f} HLc {same_digit_share(keyed(W2['HLc'])):.5f} LOS1 {same_digit_share(keyed(W2['LOS1'])):.5f}")
        print(f"{w} L={L:.4f} primes={b['primes']} pairs={b['pairs']}")
        for s in line:
            print("  " + s)


def recombine_x20(L_target, label, data_path, sub=None):
    model = {}
    cur = None
    for line in open(f"{X20}/data/model_z23.txt"):
        w = line.split()
        if w[0] == "H":
            cur = {}
            model[float(w[1])] = cur
        elif w[0] == "P":
            cur[int(w[1])] = {tuple(int(x) for x in it.split(":")[0].split(",")): float(it.split(":")[1]) for it in w[2:]}
    Lm = min(model, key=lambda t: abs(t - L_target))
    pz = json.load(open(f"{X20}/data/pair_z23.json"))
    pi = json.load(open(f"{X20}/data/pair_zinf.json"))
    blocks = read_counts(data_path)
    if sub is None:
        dat = blocks[-1]["P"]
    else:
        hi = next(x for x in blocks if x["B"] == sub[1])["P"]
        lo = next(x for x in blocks if x["B"] == sub[0])["P"]
        dat = {q: {k: hi[q][k] - lo[q].get(k, 0) for k in hi[q]} for q in hi}
    print(f"== recombined HLc = SIEVE23 + PAIRinf - PAIR23 at L={Lm:.4f}, {label} ==")
    out = {}
    for q in (3, 4, 5, 7, 8):
        dS = delta(model[Lm][q], q)[0]
        kz = min(pz[str(q)], key=lambda t: abs(float(t) - Lm))
        dz = delta(keyed(pz[str(q)][kz]), q)[0]
        di = delta(keyed(pi[str(q)][kz]), q)[0]
        dH = {k: dS[k] + di[k] - dz[k] for k in dS}
        dD, n = delta(dat[q], q)
        out[q] = dH
        print(f"  q={q} E_SIEVE23={rms(dS, dD):.5f} E_PAIRinf={rms(di, dD):.5f} E_HLc={rms(dH, dD):.5f} sig={len(units(q))/math.sqrt(n):.1e}")
    return out


def check_pred_file_vs_recombination():
    P = json.load(open(f"{X20}/PREDICTIONS_x20.json"))
    W = P["1e15"]
    rec = recombine_x20(W["L"], "1e15 blind window (reconstruction of registered prediction)", f"{X20}/data/blind_1e15.txt")
    worst = max(abs(rec[q][k] - v) for q in rec for k, v in keyed(W["P"][str(q)]["HLc"]).items())
    print(f"  max |recombined - registered HLc| at 1e15 = {worst:.2e}")


def blind_x21():
    P = json.load(open(f"{X21}/PREDICTIONS_x21.json"))
    print("== X21 blind windows, recomputed from data/blind_*.txt and PREDICTIONS_x21.json ==")
    for w, W in P["windows"].items():
        b = read_counts(f"{X21}/data/blind_{w}.txt")[-1]
        print(f"{w} primes={b['primes']} pairs={b['pairs']}")
        for qs, W2 in W["P"].items():
            q = int(qs)
            dD, n = delta(b["P"][q], q)
            E = {m: rms(keyed(W2[m]), dD) for m in ("HLc", "LOS1", "PAIRinf", "HLc23")}
            wrong = sum(1 for k in dD if (dD[k] > 0) != (keyed(W2["LOS1"])[k] > 0))
            s = f"  q={q} E_HLc={E['HLc']:.2e} E_LOS1={E['LOS1']:.2e} E_PAIR={E['PAIRinf']:.2e} E_HLc23={E['HLc23']:.2e} LOS1/HLc={E['LOS1']/E['HLc']:.0f} PAIR/HLc={E['PAIRinf']/E['HLc']:.0f} tol={W2['tol']:.1e} LOS1wrong={wrong}/{len(dD)}"
            print(s)
            if q == 5:
                print(f"     same last digit: data {same_digit_share(dD):.5f} HLc {same_digit_share(keyed(W2['HLc'])):.5f} LOS1 {same_digit_share(keyed(W2['LOS1'])):.5f}")
        for qs, W3 in W["T"].items():
            q = int(qs)
            dD, n = delta(b["T"][q], q, 3)
            print(f"  triples q={q} E_TC={rms(keyed(W3['TC']), dD):.2e} E_TS113={rms(keyed(W3['TS113']), dD):.2e} E_LOS1={rms(keyed(W3['LOS1']), dD):.2e} sig={len(units(q))**1.5/math.sqrt(n):.1e}")


def consistency(path):
    b = read_counts(path)[-1]
    t = b["P"][3]
    tot = sum(t.values())
    sums = {q: round(sum(v.values())) for q, v in b["P"].items()}
    print(f"  {path.split('/')[-1]}: pairs={b['pairs']} cell sums per q={sums}")
    if 10 not in b["P"]:
        return
    c = b["P"][10]
    print(f"     q=5 vs q=10 relabel equal={all(b['P'][5][(a, bb)] == c[(m, n)] for (a, m) in [(1,1),(2,7),(3,3),(4,9)] for (bb, n) in [(1,1),(2,7),(3,3),(4,9)])}")


if __name__ == "__main__":
    blind_x20()
    for i, name in enumerate(("E_LOS1/E_HLc", "E_PAIRinf/E_HLc", "E_HLc/sigma_cell")):
        lo = min(RATIOS, key=lambda r: r[i])
        hi = max(RATIOS, key=lambda r: r[i])
        print(f"X20 blind {name}: min {lo[i]:.1f} ({lo[3]} q={lo[4]}), max {hi[i]:.1f} ({hi[3]} q={hi[4]})")
    check_pred_file_vs_recombination()
    recombine_x20(math.log(1.005e12), "known window [1e12,1.01e12]", f"{X20}/data/known_1e12_w1e10.txt")
    recombine_x20(math.log(1.05e11), "known window [1e11,1.1e11]", f"{X20}/data/known_1e11_w1e10.txt")
    blind_x21()
    print("== internal consistency of count files ==")
    for w in ("1e13", "1e15", "1e17"):
        consistency(f"{X20}/data/blind_{w}.txt")
    for w in ("1e18", "1e19"):
        consistency(f"{X21}/data/blind_{w}.txt")
