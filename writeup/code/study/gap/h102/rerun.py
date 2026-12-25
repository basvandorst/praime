# gapH102 referee: independent exact-hull code (Andrew monotone chain, Python ints) for V(Y),
# re-run of the h100 window test at Y0 = 1e9 with a different seed, and an H-dependence test.
import sys, json, math, random

def V_of(Y):
    z = int(math.floor(Y ** 0.41)); A = int(math.isqrt(Y))
    # lower hull of the points (a, Y//a + 1), a = z+1..A, by Andrew's chain (keep left turns)
    hull = []
    for a in range(z + 1, A + 1):
        y = Y // a + 1
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (x2 - x1) * (y - y1) - (y2 - y1) * (a - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append((a, y))
    return len(hull)

def stats(V, T):
    n = len(V); m = sum(V) / n
    var = sum((v - m) ** 2 for v in V) / (n - 1); sd = var ** 0.5
    u = [(v - m) / sd for v in V]
    k4 = sum(x ** 4 for x in u) / n; k6 = sum(x ** 6 for x in u) / n
    L1 = math.log(sum(math.exp(x) for x in u) / n); L2 = math.log(sum(math.exp(2 * x) for x in u) / n)
    return dict(n=n, mean=m, sd=sd, var_over_T2=var / T ** 2, kurt=k4, M6=k6, maxabs_u=max(abs(x) for x in u),
                L1=L1, L2=L2, frac_gt2=sum(1 for x in u if abs(x) > 2) / n)

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "check":
        d = json.load(open("/tmp/claude-1000/s/369893850648/scratchpad/gapH100/tails_1000000000.json"))
        for Y, v in list(zip(d["Y"], d["V"]))[:6]:
            print(Y, v, V_of(Y))
    else:
        Y0 = int(float(sys.argv[2])); H = float(sys.argv[3]); n = int(sys.argv[4]); seed = int(sys.argv[5])
        rng = random.Random(seed); HY = int(2 * math.sqrt(Y0) * H)
        Ys = [Y0 + rng.randrange(HY) for _ in range(n)]
        V = [V_of(Y) for Y in Ys]
        T = Y0 ** (1 / 6)
        res = dict(Y0=Y0, H=H, seed=seed, **stats(V, T))
        print(json.dumps(res))
        json.dump(dict(res, V=V, Y=Ys), open(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH102/run_{Y0}_H{int(H)}_s{seed}.json", "w"))
