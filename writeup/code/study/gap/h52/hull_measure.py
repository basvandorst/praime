"""Exact hull measurement of the integer-radius deficit: mean of f0(r)/r^(2/3) over integer radii
r = R..R+H-1 against random real radii r = sqrt(S)/4, S uniform integer in [16R^2, 16(R+H)^2).
Independent of the lattice-line model (hull_dirs.analyse: exact integer arithmetic, monotone chain).
Also mode 'N': x^2 + y^2 <= N for integer N in [N0, N0 + HN), mean of f0 / N^(1/3) (= r^(-2/3) f0)."""
import sys, json, math, random, time
from hull_dirs import analyse

def summarize(vals):
    n = len(vals); m = sum(vals) / n
    sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (n - 1))
    return dict(n=n, mean=m, sd=sd, se=sd / math.sqrt(n))

if __name__ == '__main__':
    mode = sys.argv[1]
    t0 = time.time()
    if mode == 'N':
        N0 = int(sys.argv[2]); HN = int(sys.argv[3])
        vals = []
        for N in range(N0, N0 + HN):
            f0, _ = analyse(16 * N)
            vals.append(f0 / N ** (1 / 3))
        out = dict(mode='N', N0=N0, HN=HN, **summarize(vals), seconds=time.time() - t0)
        print(json.dumps(out))
        json.dump(dict(out, vals=vals), open('hull_N_%d_%d.json' % (N0, HN), 'w'))
    else:
        R = int(sys.argv[2]); H = int(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
        vi = []
        for r in range(R, R + H):
            f0, _ = analyse(16 * r * r)
            vi.append(f0 / r ** (2 / 3))
        rng = random.Random(seed)
        vr = []
        for _ in range(H):
            S = rng.randrange(16 * R * R, 16 * (R + H) ** 2); r = math.sqrt(S) / 4
            f0, _ = analyse(S)
            vr.append(f0 / r ** (2 / 3))
        si = summarize(vi); sr = summarize(vr)
        out = dict(mode='int_vs_rnd', R=R, H=H, seed=seed, int=si, rnd=sr,
                   delta=si['mean'] - sr['mean'], delta_se=math.sqrt(si['se'] ** 2 + sr['se'] ** 2),
                   seconds=time.time() - t0)
        print(json.dumps(out))
        json.dump(dict(out, vals_int=vi, vals_rnd=vr), open('hull_%d_%d.json' % (R, H), 'w'))
