"""Idea 50, P7: are the near-divisors 'the primes one level down'?
Gap distribution of ND(Y,M) in x, against a constant-intensity Poisson process."""
import json, math, random

def nd_list(Y, M, lo=None):
    A = math.isqrt(Y)
    if lo is None: lo = max(M, round(Y ** (1/3)))
    return [x for x in range(lo, A + 1) if M * min(Y % x, x - (Y % x)) < x], lo, A

def stats(Y, M):
    xs, lo, A = nd_list(Y, M)
    if len(xs) < 50: return None
    g = [xs[i+1] - xs[i] for i in range(len(xs) - 1)]
    n = len(g); mean = sum(g) / n
    var = sum((v - mean) ** 2 for v in g) / n
    ones = sum(1 for v in g if v == 1)
    # Poisson(2/M) prediction: P(gap = 1) = p where p = 2/M (next x also in ND)
    pred_ones = n * (2 / M)
    return {"Y": Y, "M": M, "n_nd": len(xs), "range": [lo, A],
            "mean_gap": round(mean, 3), "pred_mean": round(M / 2, 3),
            "mean_over_pred": round(mean / (M / 2), 4),
            "var_over_mean2": round(var / mean ** 2, 4),
            "gap1": ones, "gap1_pred": round(pred_ones, 2),
            "gap1_ratio": round(ones / pred_ones, 3) if pred_ones else None}

if __name__ == "__main__":
    rnd = random.Random(55); out = []
    for Y0 in (10**8, 10**10):
        for Y in [Y0] + [rnd.randrange(Y0, 2*Y0) for _ in range(3)]:
            for M in (32, 100):
                s = stats(Y, M)
                if s:
                    s["is_power_of_ten"] = (Y == Y0)
                    out.append(s); print(s)
    json.dump(out, open("gaps.json", "w"), indent=1)
    rnd_rows = [s for s in out if not s["is_power_of_ten"]]
    for k in ("mean_over_pred", "var_over_mean2", "gap1_ratio"):
        v = sorted(s[k] for s in rnd_rows)
        print("median", k, v[len(v)//2])
