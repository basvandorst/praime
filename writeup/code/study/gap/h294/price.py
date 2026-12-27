"""h294: (i) pooled rho and nu by scale; (ii) POST-HOC relation R6 = consecutive in x;
(iii) the price 1 + rho*nu, and the rho that a power saving would need."""
import sys, os, json, random
_D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_D, '..', 'h280')); sys.path.insert(0, _D)
import numpy as np
from passlib import block_passages
from pairs import SEED, passages, within_k_perm
from control import farey, zscore

def run(Ys, tag):
    rng = np.random.default_rng(SEED + 3)
    rows = []
    for Y in Ys:
        k, n, j, B, c0, d = passages(Y)
        xc = d['xc'][d['narrow']]
        o = np.argsort(xc)
        ia6, ib6 = o[:-1], o[1:]          # R6: consecutive passages in x (POST-HOC)
        r6, _, z6 = zscore(k, B, ia6, ib6, rng)
        ia3, ib3 = farey(k, j)
        r3, _, z3 = zscore(k, B, ia3, ib3, rng)
        # also lag 2 and 3 in x, to see the decay
        lags = {}
        for L in (2, 3, 5, 10):
            rl, _, zl = zscore(k, B, o[:-L], o[L:], rng)
            lags["lag%d" % L] = {"rho_s": rl, "z": zl}
        rows.append({"Y": int(Y), "N": int(len(k)),
                     "R6": {"rho_s": r6, "z": z6, "n": int(len(ia6)), "nu": 2.0*len(ia6)/len(k)},
                     "R3": {"rho_s": r3, "z": z3, "n": int(len(ia3)), "nu": 2.0*len(ia3)/len(k)},
                     "lags": lags})
        print(tag, Y, "N=%d | R6 %.4f z=%.2f nu=%.2f | R3 %.4f z=%.2f nu=%.2f | lags %s" % (
            len(k), r6, z6, rows[-1]['R6']['nu'], r3, z3, rows[-1]['R3']['nu'],
            {L: round(v['rho_s'], 4) for L, v in lags.items()}))
    return rows

def pooled(rows, key):
    tot = sum(r[key]['n'] for r in rows)
    return (sum(r[key]['rho_s']*r[key]['n'] for r in rows)/tot,
            float(np.mean([r[key]['nu'] for r in rows])), tot)

if __name__ == "__main__":
    rnd = random.Random(SEED)
    Y9 = [rnd.randrange(10**9, 12*10**8) for _ in range(12)]
    Y10 = [rnd.randrange(10**10, 12*10**9) for _ in range(12)]
    r9 = run(Y9, "p9"); r10 = run(Y10, "p10")
    out = {"rows9": r9, "rows10": r10, "pooled": {}}
    print()
    for tag, rows in (("1e9", r9), ("1e10", r10)):
        for key in ("R3", "R6"):
            rho, nu, tot = pooled(rows, key)
            price = 1 + rho*nu
            out["pooled"]["%s_%s" % (tag, key)] = {"rho_s": rho, "nu": nu, "n_pairs": tot,
                "one_plus_rho_nu": price, "amplitude_factor": float(np.sqrt(abs(price))),
                "rho_needed_for_full_cancellation": -1.0/nu}
            print("%-5s %s: rho=%+.4f nu=%.2f  1+rho*nu=%.4f  amplitude x%.3f   "
                  "(rho needed for 1+rho*nu=0 is %+.4f, we are a factor %.2f short)"
                  % (tag, key, rho, nu, price, np.sqrt(abs(price)), -1.0/nu, (1.0/nu)/abs(rho)))
    json.dump(out, open("price.json", "w"), indent=1)
