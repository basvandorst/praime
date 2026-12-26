# gapH142 referee: own block table at Y = 10^9 + 7 (bottom block and [2z, 4z)), plain integers, strict vertices.
import math, sys, json
Y = int(sys.argv[1]) if len(sys.argv) > 1 else 10**9 + 7
cp = 0.692543094
z = int(round(Y ** (1 / 3)))
while z ** 3 > Y: z -= 1
while (z + 1) ** 3 <= Y: z += 1
A = math.isqrt(Y)
pts = [(x, Y // x + 1) for x in range(z + 1, A + 1)]
H = []
for p in pts:
    while len(H) >= 2:
        (ox, oy), (qx, qy) = H[-2], H[-1]
        if (qx - ox) * (p[1] - oy) - (qy - oy) * (p[0] - ox) <= 0: H.pop()
        else: break
    H.append(p)
vx = [h[0] for h in H]
out = []
for (lo, hi) in [(z, 2 * z), (2 * z, 4 * z), (8 * z, 16 * z)]:
    hi = min(hi, A + 1)
    xs = [x for x in range(max(lo, z + 1), hi)]
    N = len(xs)
    V = sum(1 for x in vx if lo <= x < hi)
    law = cp * Y ** (1 / 3) * math.log(hi / lo)
    al = sorted((Y % x) / x for x in xs)
    be = sorted(((Y / x) / x) % 1.0 for x in xs)
    G = 50
    def disc1(s):
        return max(abs(sum(1 for v in s if v <= i / G) / N - i / G) for i in range(1, G + 1))
    Da, Db = disc1(al), disc1(be)
    out.append(dict(lo=lo, hi=hi, N=N, V=V, law=law, rel=(V - law) / law, Da=Da, Db=Db))
    print(f"[{lo},{hi}) N={N} V={V} law={law:.1f} rel={(V-law)/law:+.3f} D_alpha={Da:.3f} D_beta'={Db:.3f}")
print(f"total V={len(H)} mu={cp*Y**(1/3)*math.log(A/z):.1f}")
json.dump(dict(Y=Y, z=z, A=A, V=len(H), blocks=out), open(f"blocks2_{Y}.json", "w"))
