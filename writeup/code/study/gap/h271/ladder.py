"""h271: Li's degree ladder priced in exact rationals, against section 276's table."""
from fractions import Fraction as F
import json

OURS = {1:F(2,5), 2:F(5,14), 3:F(1,3), 4:F(7,22), 5:F(4,13),
        6:F(3,10), 7:F(5,17), 8:F(11,38)}

def curvature(R):          # h >= (R+3)/(4R+6), from Lemma 9's own consequence
    return F(R+3, 4*R+6)

def tri(R):                # table keys K^(R(R+1)/2)
    return R*(R+1)//2

def table_balance(R):      # h = T/(3T+1): balance M^(T/(T+1)) against H, M = N^(1-2h)
    T = tri(R)
    return F(T, 3*T+1)

out = {"identity": {}, "ladder": {}}
ok = True
for d in range(1, 9):
    lhs, rhs = OURS[d], curvature(d)
    same = (lhs == rhs)
    ok &= same
    out["identity"][d] = {"ours": str(lhs), "li": str(rhs), "equal": same}
print("IDENTITY ours == (d+3)/(4d+6):", "ALL EQUAL" if ok else "MISMATCH")
for d in range(1, 9):
    r = out["identity"][d]
    print("  d=%d  ours %-6s  Li %-6s  %s" % (d, r["ours"], r["li"], "=" if r["equal"] else "DIFFER"))
print("  limit R->inf:", F(1,4), "== 1/4")

print()
print("Ladder: max(curvature, table-balance), exact rationals")
print("  R   T=R(R+1)/2   curvature   table-bal   max        float")
best = None
for R in range(2, 13):
    c, t = curvature(R), table_balance(R)
    m = max(c, t)
    out["ladder"][R] = {"T": tri(R), "curv": str(c), "table": str(t), "max": str(m),
                        "float": float(m)}
    if best is None or m < best[1]: best = (R, m)
    print("  %-3d %-12d %-11s %-11s %-10s %.6f" % (R, tri(R), c, t, m, float(m)))
print("  optimum: R =", best[0], "at", best[1], "=", float(best[1]))
print("  Li's unrestricted claim N^(10/31):", table_balance(4), "==", F(10,31),
      table_balance(4) == F(10,31))
print("  table-balance limit R->inf = 1/3 (restores the wall he beat)")

# crossover: table size K^T with K = N^(1/28) at his operating point
print()
print("Table size at Li's operating point K = N^(1/28): K^T = N^(T/28)")
for R in range(2, 10):
    T = tri(R)
    print("  R=%d  T=%-3d size N^%-8s  vs band N^(1/3): %s   vs whole problem N^1: %s"
          % (R, T, F(T,28), "exceeds" if F(T,28) > F(1,3) else "within",
             "exceeds" if F(T,28) > 1 else "within"))
first_band  = min(R for R in range(2,30) if F(tri(R),28) > F(1,3))
first_whole = min(R for R in range(2,30) if F(tri(R),28) >= 1)
print("  first degree whose table exceeds the band Y^(1/3):", first_band)
print("  first degree whose table reaches the whole problem N^1:", first_whole)
out["crossover"] = {"band": first_band, "whole": first_whole,
                    "optimum_R": best[0], "optimum": str(best[1]),
                    "identity_all_equal": ok}
out["li_bracket"] = {"deg4_floor": str(F(7,22)), "li_final": str(F(9,28)),
                     "deg3_knife": str(F(1,3)),
                     "ordered": F(7,22) < F(9,28) < F(1,3)}
print()
print("Bracket: 7/22 < 9/28 < 1/3 ?", out["li_bracket"]["ordered"],
      " (%.6f < %.6f < %.6f)" % (7/22, 9/28, 1/3))
json.dump(out, open("ladder.json","w"), indent=1)
