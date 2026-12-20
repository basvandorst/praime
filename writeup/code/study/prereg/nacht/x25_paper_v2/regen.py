import json, math, sys
from math import gcd, log

N = "/home/bas/tien-experimenten/nacht"
X20 = f"{N}/x20_consecutive"
X21 = f"{N}/x21_consec2"
FIXED = json.load(open(f"{N}/x24_consec_theory/out/los_constants_fixed.json"))
OLD = json.load(open(f"{X21}/data/los_constants.json"))
OLD.update(json.load(open(f"{X21}/data/los_constants_new.json")))
OLD20 = json.load(open(f"{X20}/data/los_constants.json"))


def read_counts(path):
    last = None
    for line in open(path):
        w = line.split()
        if not w:
            continue
        if w[0] == "B":
            last = {"pairs": int(w[5]), "P": {}}
        elif w[0] == "P":
            t = {}
            for item in w[2:]:
                k, v = item.split(":")
                t[tuple(int(x) for x in k.split(","))] = float(v)
            last["P"][int(w[1])] = t
    return last


def phi(q):
    return sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)


def delta(table, q):
    f = phi(q)
    keys = [k for k in table if all(gcd(x, q) == 1 for x in k)]
    tot = sum(table[k] for k in keys)
    return {k: f * f * table[k] / tot - 1 for k in keys}, tot


def keyed(d):
    return {tuple(int(x) for x in k.split(",")): v for k, v in d.items()}


def rms(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in b) / len(b))


def los1(C, q, L):
    c = C[str(q)]
    return {tuple(int(x) for x in k.split(",")): c["c1"][k] * log(L) / L + c["c2"][k] / L for k in c["c1"]}


def d1_term(q, L):
    f = phi(q)
    return {k: 0.375 * (1 - f * (k[0] == k[1])) * (log(L) / L) ** 2 for k in los1(FIXED, q, L)}


def wrong(model, data):
    return sum(1 for k in data if (model[k] > 0) != (data[k] > 0))


def share(L1, PA, H):
    num = sum((PA[k] - L1[k]) * (H[k] - L1[k]) for k in H)
    den = sum((H[k] - L1[k]) ** 2 for k in H)
    return num / den


def diag_mean(d):
    ks = [k for k in d if k[0] == k[1]]
    return sum(d[k] for k in ks) / len(ks)


def windows():
    P20 = json.load(open(f"{X20}/PREDICTIONS_x20.json"))
    for w, W in P20.items():
        yield "X20", w, W, f"{X20}/data/blind_{w}.txt", OLD20
    P21 = json.load(open(f"{X21}/PREDICTIONS_x21.json"))["windows"]
    for w, W in P21.items():
        yield "X21", w, W, f"{X21}/data/blind_{w}.txt", OLD


rows = []
for rnd, w, W, path, Cold in windows():
    b = read_counts(path)
    L = W["L"]
    for qs, W2 in W["P"].items():
        q = int(qs)
        dD, n = delta(b["P"][q], q)
        reg = keyed(W2["LOS1"])
        old = los1(Cold, q, L)
        new = los1(FIXED, q, L)
        PA, H = keyed(W2["PAIRinf"]), keyed(W2["HLc"])
        rows.append(dict(
            rnd=rnd, w=w, q=q, L=L, n=n, sig=phi(q) / math.sqrt(n), cells=len(dD),
            reg_vs_old=max(abs(reg[k] - old[k]) for k in reg),
            E_old=rms(reg, dD), E_new=rms(new, dD), E_pair=rms(PA, dD), E_hlc=rms(H, dD),
            E_d1=rms({k: new[k] + d1_term(q, L)[k] for k in new}, dD),
            ws_old=wrong(reg, dD), ws_new=wrong(new, dD), ws_pair=wrong(PA, dD), ws_hlc=wrong(H, dD),
            sh_old=share(reg, PA, H), sh_new=share(new, PA, H),
            r3_old=diag_mean(dD) - diag_mean(reg), r3_new=diag_mean(dD) - diag_mean(new),
            sep_old=rms(H, reg), sep_new=rms(H, new), tol=W2.get("tol"),
            same_digit=None,
        ))

print("check 1: registered LOS1 equals c1 LL/L + c2/L with the old constants at the registered L")
print(f"  max |registered - recomputed(old)| over all windows and q = {max(r['reg_vs_old'] for r in rows):.2e}")
print()
print("check 2: constants that change (max |c2_fixed - c2_old|)")
for q in ("3", "4", "5", "7", "8", "9", "11", "16"):
    print(f"  q={q}: {max(abs(FIXED[q]['c2'][k] - OLD[q]['c2'][k]) for k in FIXED[q]['c2']):.4f}")
print()
print("table A: per window and q (E = RMS over cells vs data)")
print("| round | window | q | sigma | E_LOS1 old | E_LOS1 fixed | E_LOS1fixed+d1 | E_PAIRinf | E_HLc | LOS1/HLc old | LOS1/HLc fixed | wrong sign old/fixed/PAIRinf/HLc | share(i) old | share(i) fixed |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    print(f"| {r['rnd']} | {r['w']} | {r['q']} | {r['sig']:.1e} | {r['E_old']:.2e} | {r['E_new']:.2e} | {r['E_d1']:.2e} | {r['E_pair']:.2e} | {r['E_hlc']:.2e} | {r['E_old']/r['E_hlc']:.1f} | {r['E_new']/r['E_hlc']:.1f} | {r['ws_old']}/{r['ws_new']}/{r['ws_pair']}/{r['ws_hlc']} of {r['cells']} | {r['sh_old']:.2f} | {r['sh_new']:.2f} |")
print()


def rng(sel, key):
    v = [key(r) for r in rows if sel(r)]
    lo = min(v); hi = max(v)
    return lo, hi


for rnd in ("X20", "X21"):
    for label, key in (("old", lambda r: r["E_old"] / r["E_hlc"]), ("fixed", lambda r: r["E_new"] / r["E_hlc"])):
        lo, hi = rng(lambda r: r["rnd"] == rnd, key)
        arg_lo = min((r for r in rows if r["rnd"] == rnd), key=key)
        arg_hi = max((r for r in rows if r["rnd"] == rnd), key=key)
        print(f"{rnd} E_LOS1/E_HLc ({label}): {lo:.1f} ({arg_lo['w']} q={arg_lo['q']}) to {hi:.1f} ({arg_hi['w']} q={arg_hi['q']})")
    lo, hi = rng(lambda r: r["rnd"] == rnd and r["q"] == 7, lambda r: r["E_new"] / r["E_hlc"])
    print(f"{rnd} q=7 E_LOS1fixed/E_HLc: {lo:.1f} to {hi:.1f}")
    lo, hi = rng(lambda r: r["rnd"] == rnd and r["q"] == 7, lambda r: r["E_old"] / r["E_hlc"])
    print(f"{rnd} q=7 E_LOS1old/E_HLc: {lo:.1f} to {hi:.1f}")
    lo, hi = rng(lambda r: r["rnd"] == rnd and r["q"] == 7, lambda r: r["E_new"])
    print(f"{rnd} q=7 E_LOS1fixed: {lo:.2e} to {hi:.2e}")
    lo, hi = rng(lambda r: r["rnd"] == rnd and r["q"] == 7, lambda r: r["E_old"] / r["E_new"])
    print(f"{rnd} q=7 E_LOS1old/E_LOS1fixed: {lo:.2f} to {hi:.2f}")
print()
print("registered rules re-evaluated post hoc with the fixed constants (verdicts stay as registered)")
x20 = [r for r in rows if r["rnd"] == "X20"]
agree_old = sum(r["cells"] - r["ws_old"] for r in x20)
agree_new = sum(r["cells"] - r["ws_new"] for r in x20)
tot = sum(r["cells"] for r in x20)
print(f"  X20 R2 sign agreement: registered constants {agree_old}/{tot} = {agree_old/tot:.4f}; fixed {agree_new}/{tot} = {agree_new/tot:.4f}")
print(f"  X20 R3 (diag data - diag LOS1 < 0): old {sum(r['r3_old'] < 0 for r in x20)}/25, fixed {sum(r['r3_new'] < 0 for r in x20)}/25")
for r in x20:
    if r["q"] == 7:
        print(f"    {r['w']} q=7 diag data - diag LOS1: old {r['r3_old']:+.5f} fixed {r['r3_new']:+.5f}")
print(f"  X20 R5 (E_HLc < E_LOS1/10): old {sum(r['E_hlc'] < r['E_old']/10 for r in x20)}/25, fixed {sum(r['E_hlc'] < r['E_new']/10 for r in x20)}/25")
x21 = [r for r in rows if r["rnd"] == "X21"]
print(f"  X21 S3 (E_HLc < E_LOS1/10): old {sum(r['E_hlc'] < r['E_old']/10 for r in x21)}/24, fixed {sum(r['E_hlc'] < r['E_new']/10 for r in x21)}/24")
print("  X21 exploratory LOS1 wrong-sign counts, fixed constants:")
for r in x21:
    if r["q"] in (7, 11, 16):
        print(f"    {r['w']} q={r['q']}: old {r['ws_old']}, fixed {r['ws_new']}, PAIRinf {r['ws_pair']}, HLc {r['ws_hlc']} of {r['cells']}")
print("  X21 registered separation |HLc - LOS1| in tol units, q=7:")
for r in x21:
    if r["q"] == 7:
        print(f"    {r['w']}: old {r['sep_old']/r['tol']:.1f} tol, fixed {r['sep_new']/r['tol']:.1f} tol")
print()
print("share of the LOS1->HLc shift carried by PAIRinf-LOS1 (projection), fixed constants, range over windows")
for q in (3, 4, 5, 7, 8, 9, 11, 16):
    for rnd in ("X20", "X21"):
        v = [r for r in rows if r["q"] == q and r["rnd"] == rnd]
        if not v:
            continue
        print(f"  q={q:2d} {rnd}: old {min(r['sh_old'] for r in v):.2f}-{max(r['sh_old'] for r in v):.2f}  fixed {min(r['sh_new'] for r in v):.2f}-{max(r['sh_new'] for r in v):.2f}")
print()
print("post hoc: does adding d1 (LL/L)^2 = (3/4) c1 (LL/L)^2 to fixed LOS1 reduce the error against data?")
for q in (3, 4, 5, 7, 8, 9, 11, 16):
    v = [r for r in rows if r["q"] == q]
    f = [r["E_new"] / r["E_d1"] for r in v]
    print(f"  q={q:2d}: E_LOS1fixed/E_(LOS1fixed+d1) = {min(f):.2f} to {max(f):.2f} over {len(v)} windows")
print()
print("example cells")
for rnd, w, W, path, Cold in windows():
    if w not in ("1e13", "1e15", "1e19"):
        continue
    b = read_counts(path)
    dD, n = delta(b["P"][7], 7)
    W2 = W["P"]["7"]
    new = los1(FIXED, 7, W["L"])
    for k in ((4, 1), (1, 1)):
        print(f"  {w} q=7 {k}: data {dD[k]:+.4f} HLc {keyed(W2['HLc'])[k]:+.4f} PAIRinf {keyed(W2['PAIRinf'])[k]:+.4f} LOS1 old {keyed(W2['LOS1'])[k]:+.4f} fixed {new[k]:+.4f}")
json.dump(rows, open("/home/bas/tien-experimenten/nacht/x25_paper_v2/regen_rows.json", "w"), indent=0)
