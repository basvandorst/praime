# Synthesis prediction for a cell from its exact sieved-integer pieces + prime counts (PNT-level input) + two constants from training:
#   S_part^p = delta S_part^int + b_part + thinning noise,  b_sm = 0,  b_ro = -c P  (c = 0.00165),  HL enhancement F_sm of own_sm.
#   V^syn = F_sm delta own_sm^int + delta own_ro^int + delta X^int + (2 b delta E[S_ro^int] + b^2)/P + 2 b delta E[S_sm^int]/P
# argv: tag (needs pieces_{tag}_int.json and hl_{tag}.json for P).  Writes pred_{tag}.json.
import json, sys
tag = sys.argv[1]; C_SHIFT = 0.00165; F_SM = 1.04
pi = json.load(open(f"pieces_{tag}_int.json")); hl = json.load(open(f"hl_{tag}.json"))
out = {"c": C_SHIFT, "F_sm": F_SM}
for key, r in pi.items():
    P = hl[key]["P"]; J = r["J"]; d = P / J; b = -C_SHIFT * P
    own_sm = F_SM * d * r["int_own_sm"]; own_ro = d * r["int_own_ro"] + (2 * b * d * r["int_ESro"] + b * b) / P
    X = d * r["int_X"] + 2 * b * d * r["int_ESsm"] / P
    V = own_sm + own_ro + X
    out[key] = dict(P=P, J=J, delta=d, b=b, own_sm=own_sm, own_ro=own_ro, X=X, V=V, Q_HL=hl[key]["Q"], thin_V=d * r["int_V"])
    print(f"{key:7s} P={P:8.0f} delta={d:.4f} b={b:+7.1f} | own_sm={own_sm:+.3f} own_ro={own_ro:+.3f} X={X:+.3f} | V_syn={V:+.3f}  (pure thinning {d*r['int_V']:+.3f}; Q_HL {hl[key]['Q']:+.3f})")
json.dump(out, open(f"pred_{tag}.json", "w"), indent=1)
