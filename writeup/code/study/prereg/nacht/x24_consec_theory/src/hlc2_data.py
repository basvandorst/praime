import sys, json
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from common import *
from lib21 import parse_counts
X20 = "/home/bas/tien-experimenten/nacht/x20_consecutive"
Cn = json.load(open(f"{W}/out/los_constants_fixed.json"))
wins = [(f"{X20}/data/blind_1e{e}.txt", 10 ** e, 4e10) for e in (15, 16, 17)] + [(f"{BASE}/data/blind_{w}.txt", X, 1e11) for w, X in (("1e18", 10 ** 18), ("4e18", 4 * 10 ** 18), ("1e19", 10 ** 19))]
print("window q | sigma | E_data: LOS1fix PAIRinf HLc113 HLc2_113 | |HLc2-HLc| | share(i)=pair-level part of shift (fixed LOS1), q-formulation")
for path, X, ln in wins:
    D = parse_counts(path); L = round(log(X + ln / 2), 6)
    N = D["pairs"]
    for q in (3, 4, 5, 7, 8):
        d = norm(D["P"][q], q)
        S = load_soe(q); Z = load_soe(q, f"{W}/out/soez_q{q}_z113.txt")
        if L not in S: continue
        H = hlc(q, L)
        si = norm({k: v[0] + v[1] + v[2] for k, v in S[L].items()}, q)
        sz = norm({k: v[0] + v[1] + v[2] for k, v in Z[L].items()}, q)
        pi_ = norm({k: v[0] for k, v in S[L].items()}, q)
        pz = norm({k: v[0] for k, v in Z[L].items()}, q)
        H2 = {k: H[k] - (pi_[k] - pz[k]) + (si[k] - sz[k]) for k in H}
        l1 = los1(Cn, q, L)
        tot = {k: H[k] - l1[k] for k in H}; pp = {k: pi_[k] - l1[k] for k in H}
        share = sum(tot[k] * pp[k] for k in H) / sum(tot[k] ** 2 for k in H)
        sig = phi(q) / N ** 0.5
        print(f"{X:.0e} {q} | {sig:.1e} | {rms(l1,d):.2e} {rms(pi_,d):.2e} {rms(H,d):.2e} {rms(H2,d):.2e} | {rms(H2,H):.1e} | {share:.2f}")
