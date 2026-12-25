"""gapH49: Lipschitz test for f_0(r): max |f_0(r+d) - f_0(r)| / (d R) over random r in [R, 1.01R],
d = c R^(-1/3), c in {0.25, 1, 4}; also the number of lattice points entering (r+d)K \\ rK, for the rotated ellipse."""
import sys, json, math
import numpy as np
sys.path.insert(0, ".")
from ellipse_hull import column_extremes, hull_vertices


def npoints(xi, ylo, yhi):
    return int((yhi - ylo + 1).sum())


def main():
    R = float(sys.argv[1]); nr = int(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    rs = rng.uniform(R, 1.01 * R, nr)
    out = dict(R=R, n=nr, rows=[])
    for cfac in (0.25, 1.0, 4.0):
        d = cfac * R ** (-1 / 3)
        ratios = []; enter = []; dfs = []
        for r in rs:
            a = column_extremes(r); b = column_extremes(r + d)
            f0a = hull_vertices(*a); f0b = hull_vertices(*b)
            dfs.append(f0b - f0a)
            ratios.append(abs(f0b - f0a) / (d * R))
            enter.append(npoints(*b) - npoints(*a))
        ratios = np.array(ratios); dfs = np.array(dfs); enter = np.array(enter)
        row = dict(c=cfac, d=d, max_ratio=float(ratios.max()), mean_ratio=float(ratios.mean()),
                   max_abs_df=int(np.abs(dfs).max()), mean_df=float(dfs.mean()), sd_df=float(dfs.std()),
                   mean_enter=float(enter.mean()), f0_scale=float(0.54967 * 5.29944 * R ** (2 / 3)),
                   max_abs_df_over_f0=float(np.abs(dfs).max() / (0.54967 * 5.29944 * R ** (2 / 3))))
        out["rows"].append(row)
        print(row)
    json.dump(out, open(f"lip_{int(R)}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
