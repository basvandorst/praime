import sys, math, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x21_consec2/src")
from lib21 import parse_model, deltas, pair_frac, model_at, phi, los1, load_const, BASE
from math import gcd, log

W = "/home/bas/tien-experimenten/nacht/x24_consec_theory"

def load_soe(q, path=None):
    out, L = {}, None
    for line in open(path or f"{W}/out/soe_q{q}.txt"):
        w = line.split()
        if w[0] == "L":
            L = round(float(w[1]), 6); out[L] = {}
            continue
        a, b = int(w[0]), int(w[1])
        out[L][(a, b)] = [float(x) for x in w[2:]]
    return out

def norm(t, q):
    return deltas(t, q)[0]

MF = parse_model(f"{BASE}/data/modelF_z113_x20heights.txt")
MD = parse_model(f"{BASE}/data/modelD_z113_n1e12.txt")
MB = parse_model(f"{BASE}/data/modelB_z71_n1e12.txt")
MA = parse_model(f"{BASE}/data/modelA_z71_x20heights.txt")

def hlc(q, L, z=113):
    for M in ((MF, MD) if z == 113 else (MA, MB)):
        try:
            m = model_at(M, L)
        except Exception:
            continue
        dS = norm(m["P"][q], q)
        pz = norm(pair_frac(f"{BASE}/data/pair_z{z}.json", q, L), q)
        pi = norm(pair_frac(f"{BASE}/data/pair_zinf.json", q, L), q)
        return {k: dS[k] + pi[k] - pz[k] for k in dS}
    return None

def rms(d, ref):
    ks = list(ref)
    return math.sqrt(sum((d[k] - ref[k]) ** 2 for k in ks) / len(ks))
