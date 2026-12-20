import json, math, os
from math import gcd, log

BASE = "/home/bas/tien-experimenten/nacht/x21_consec2"
X20 = "/home/bas/tien-experimenten/nacht/x20_consecutive"

def parse_table(tok):
    t = {}
    for item in tok:
        k, v = item.split(":")
        t[tuple(int(x) for x in k.split(","))] = float(v)
    return t

def parse_counts(path):
    cur = None
    for line in open(path):
        w = line.split()
        if w[0] == "B":
            cur = {"boundary": int(w[1]), "primes": int(w[3]), "pairs": int(w[5]), "P": {}, "T": {}}
        elif w[0] in ("P", "T"):
            cur[w[0]][int(w[1])] = parse_table(w[2:])
    return cur

def parse_model(path):
    out, cur = {}, None
    for line in open(path):
        w = line.split()
        if w[0] == "H":
            cur = {"P": {}, "T": {}}
            out[round(float(w[1]), 6)] = cur
        elif w[0] in ("P", "T"):
            cur[w[0]][int(w[1])] = parse_table(w[2:])
    return out

def phi(q):
    return sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)

def deltas(t, q, r=2):
    f = phi(q)
    keys = [k for k in t if all(gcd(x, q) == 1 for x in k)]
    tot = sum(t[k] for k in keys)
    return {k: f ** r * t[k] / tot - 1 for k in keys}, tot

def rms(d, ref):
    ks = list(ref)
    return math.sqrt(sum((d[k] - ref[k]) ** 2 for k in ks) / len(ks))

def load_const():
    c = json.load(open(f"{BASE}/data/los_constants.json"))
    p = f"{BASE}/data/los_constants_new.json"
    if os.path.exists(p):
        c.update(json.load(open(p)))
    return c

def los1(C, q, L):
    c = C[str(q)]
    LL = log(L)
    return {tuple(int(x) for x in k.split(",")): c["c1"][k] * LL / L + c["c2"][k] / L for k in c["c1"]}

def los_triple(C, q, L):
    c = C[str(q)]
    f = phi(q)
    units = [a for a in range(q) if gcd(a, q) == 1]
    c2 = {tuple(int(x) for x in k.split(",")): v for k, v in c["c2"].items()}
    LL = log(L)
    out = {}
    for a in units:
        for b in units:
            for cc in units:
                c1 = f / 2 * (2 / f - (a == b) - (b == cc))
                s = c2[(a, b)] + c2[(b, cc)] + f / 2 * (1 / f - (a == cc))
                out[(a, b, cc)] = c1 * LL / L + s / L
    return out

def pair_frac(path, q, L):
    d = json.load(open(path))[str(q)]
    key = min(d, key=lambda k: abs(float(k) - L))
    assert abs(float(key) - L) < 1e-5
    return {tuple(int(x) for x in k.split(",")): v for k, v in d[key].items()}

def model_at(M, L):
    key = min(M, key=lambda t: abs(t - L))
    assert abs(key - L) < 1e-5
    return M[key]

def hlc_pairs(M, z, q, L):
    dS = deltas(model_at(M, L)["P"][q], q)[0]
    pz = deltas(pair_frac(f"{BASE}/data/pair_z{z}.json", q, L), q)[0]
    pi = deltas(pair_frac(f"{BASE}/data/pair_zinf.json", q, L), q)[0]
    return {k: dS[k] + pi[k] - pz[k] for k in dS}, dS

def pairinf(q, L):
    return deltas(pair_frac(f"{BASE}/data/pair_zinf.json", q, L), q)[0]

def triple_corrected(M, z, q, L):
    t = model_at(M, L)["T"][q]
    dS = deltas(t, q, 3)[0]
    pz = deltas(pair_frac(f"{BASE}/data/pair_z{z}.json", q, L), q)[0]
    pi = deltas(pair_frac(f"{BASE}/data/pair_zinf.json", q, L), q)[0]
    e = {k: (1 + pi[k]) / (1 + pz[k]) - 1 for k in pz}
    f = phi(q)
    w = {k: (1 + dS[k]) * (1 + e[(k[0], k[1])] + e[(k[1], k[2])]) for k in dS}
    tot = sum(w.values())
    return {k: f ** 3 * v / tot - 1 for k, v in w.items()}, dS

def triple_markov_from(Mlo, Mhi, q, L):
    tlo = deltas(model_at(Mlo, L)["T"][q], q, 3)[0]
    thi = deltas(model_at(Mhi, L)["T"][q], q, 3)[0]
    plo = deltas(model_at(Mlo, L)["P"][q], q)[0]
    phi_ = deltas(model_at(Mhi, L)["P"][q], q)[0]
    e = {k: (1 + phi_[k]) / (1 + plo[k]) - 1 for k in plo}
    f = phi(q)
    w = {k: (1 + tlo[k]) * (1 + e[(k[0], k[1])] + e[(k[1], k[2])]) for k in tlo}
    tot = sum(w.values())
    pred = {k: f ** 3 * v / tot - 1 for k, v in w.items()}
    return pred, tlo, thi
