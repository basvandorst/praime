import sys, json
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from common import *
from lib21 import parse_counts
Cold = load_const()
Cnew = json.load(open(f"{W}/out/los_constants_fixed.json"))
X20 = "/home/bas/tien-experimenten/nacht/x20_consecutive"
wins = [(f"{X20}/data/blind_1e{e}.txt", 10 ** e, 4e10) for e in (13, 14, 15, 16, 17)] + [(f"{BASE}/data/blind_{w}.txt", X, 1e11) for w, X in (("1e18", 10 ** 18), ("4e18", 4 * 10 ** 18), ("1e19", 10 ** 19))]
print("window q | E_LOS1(X20 constants) E_LOS1(fixed) | wrong-sign cells old/fixed (vs data) | E_HLc")
for path, X, ln in wins:
    D = parse_counts(path)
    L = log(X + ln / 2)
    for q in (7,):
        d = norm(D["P"][q], q)
        lo = los1(Cold, q, L); ln_ = los1(Cnew, q, L)
        H = hlc(q, round(L, 6))
        ws = lambda m: sum(1 for k in d if (m[k] > 0) != (d[k] > 0))
        eh = f"{rms(H, d):.2e}" if H else "-"
        print(f"{X:.0e} {q} | {rms(lo,d):.2e} {rms(ln_,d):.2e} | {ws(lo)}/{ws(ln_)} of {len(d)} | {eh}")
