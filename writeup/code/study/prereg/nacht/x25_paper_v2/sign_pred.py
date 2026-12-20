import json, sys
sys.argv = [sys.argv[0]]
src = open("/home/bas/tien-experimenten/nacht/x25_paper_v2/regen.py").read().split("rows = []")[0]
exec(src)
print("cells where LOS1 and the registered HLc disagree in sign (the X21 'predicted' wrong-sign count), old vs fixed constants")
for rnd, w, W, path, Cold in windows():
    for qs, W2 in W["P"].items():
        q = int(qs)
        if q not in (7, 11, 16):
            continue
        H = keyed(W2["HLc"])
        old = keyed(W2["LOS1"])
        new = los1(FIXED, q, W["L"])
        print(f"  {rnd} {w} q={q}: old {wrong(old, H)}, fixed {wrong(new, H)} of {len(H)}")
