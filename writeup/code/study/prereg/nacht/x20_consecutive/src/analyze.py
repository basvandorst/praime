import json, math, sys, glob, os
from math import gcd, log

BASE = "/home/bas/tien-experimenten/nacht/x20_consecutive"
CONST = json.load(open(f"{BASE}/data/los_constants.json"))

def parse_table(tok):
    t = {}
    for item in tok:
        k, v = item.split(":")
        t[tuple(int(x) for x in k.split(","))] = float(v)
    return t

def parse_pairs(path):
    dumps = []
    cur = None
    for line in open(path):
        w = line.split()
        if w[0] == "B":
            cur = {"boundary": int(w[1]), "primes": int(w[3]), "pairs": int(w[5]), "P": {}, "T": {}}
            dumps.append(cur)
        elif w[0] == "P":
            cur["P"][int(w[1])] = parse_table(w[2:])
        elif w[0] == "T":
            cur["T"][int(w[1])] = parse_table(w[2:])
    return dumps

def diff(d1, d0):
    r = {"P": {}, "T": {}, "pairs": d1["pairs"] - (d0["pairs"] if d0 else 0)}
    for kind in ("P", "T"):
        for q, t in d1[kind].items():
            r[kind][q] = {k: v - (d0[kind][q].get(k, 0) if d0 else 0) for k, v in t.items()}
    return r

def parse_model(path):
    out = {}
    cur = None
    for line in open(path):
        w = line.split()
        if w[0] == "H":
            cur = {"P": {}, "T": {}}
            out[round(float(w[1]), 6)] = cur
        elif w[0] == "P":
            cur["P"][int(w[1])] = parse_table(w[2:])
        elif w[0] == "T":
            cur["T"][int(w[1])] = parse_table(w[2:])
    return out

def phi(q):
    return sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)

def deltas(t, q, r=2):
    f = phi(q)
    keys = [k for k in t if all(gcd(x, q) == 1 for x in k)]
    tot = sum(t[k] for k in keys)
    return {k: f ** r * t[k] / tot - 1 for k in keys}, tot

def los1(q, L, r=2):
    c = CONST[str(q)]
    LL = log(L)
    if r == 2:
        return {tuple(int(x) for x in k.split(",")): c["c1"][k] * LL / L + c["c2"][k] / L for k in c["c1"]}
    return None

def los_triple(q, L):
    sys.path.insert(0, f"{BASE}/src")
    c = CONST[str(q)]
    f = phi(q)
    units = [a for a in range(q) if gcd(a, q) == 1]
    c2 = {tuple(int(x) for x in k.split(",")): v for k, v in c["c2"].items()}
    LL = log(L)
    out = {}
    for a in units:
        for b in units:
            for cc in units:
                trip = (a, b, cc)
                rr = 3
                c1 = f / 2 * ((rr - 1) / f - (a == b) - (b == cc))
                s = c2[(a, b)] + c2[(b, cc)] + f / 2 * ((rr - 2) / f - (a == cc))
                out[trip] = c1 * LL / L + s / L
    return out

def rms(d, ref):
    ks = list(ref)
    return math.sqrt(sum((d[k] - ref[k]) ** 2 for k in ks) / len(ks))

def summarize(label, L, data_t, model_t, q, r=2):
    dD, n = deltas(data_t, q, r)
    dL = los1(q, L) if r == 2 else los_triple(q, L)
    dM, _ = deltas(model_t, q, r)
    sig = math.sqrt(sum(1 / (n / phi(q) ** r) for _ in [0]))
    return {"label": label, "q": q, "r": r, "L": L, "N": n, "rms_data": rms({k: 0 for k in dD}, dD), "rms_err_los1": rms(dL, dD), "rms_err_model": rms(dM, dD), "stat_sigma_delta": sig, "dD": dD, "dL": dL, "dM": dM}
