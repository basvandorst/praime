import json, sys
sys.argv = [sys.argv[0]]
exec(open("/home/bas/tien-experimenten/nacht/x25_paper_v2/check_s0c.py").read().split("for q in (3, 7):")[0])
OLDALL = dict(OLD)
OLDALL.update(json.load(open(f"{N}/x21_consec2/data/los_constants_new.json")))
print("c2(q;a,b) rebuilt from direct smoothed singular-series sums at H = 8000 (v != 0) and the closed form (v = 0)")
for q in (4, 5, 8, 9, 11, 16):
    acc = smoothed(q, 8000)
    S = {0: s0c_zero(q)}
    S.update({v: acc[v] for v in range(1, q)})
    mine = c2_from(q, S)
    dfix = max(abs(mine[k] - FIXED[str(q)]["c2"][k]) for k in mine)
    dold = max(abs(mine[k] - OLDALL[str(q)]["c2"][k]) for k in mine)
    big = max(abs(v) for v in mine.values())
    used_odd = q % 2 == 0
    print(f"  q={q:2d}: max|c2| {big:.3f}; max |direct - fixed| = {dfix:.4f}; max |direct - registered| = {dold:.4f}")
    if q == 16:
        s_odd = max(abs(acc[v] - FIXED['16']['S0c'][str(v)]) for v in range(1, 16, 2))
        s_odd_old = max(abs(acc[v] - OLDALL['16']['S0c'][str(v)]) for v in range(1, 16, 2))
        print(f"        S0c(16, odd v): max |direct - fixed| = {s_odd:.4f}, max |direct - registered| = {s_odd_old:.4f} (odd v never enters c2(16), since b - a is even)")
