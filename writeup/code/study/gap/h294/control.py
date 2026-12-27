"""h294 controls for the one relation that showed structure (R3, Farey neighbours):
 (a) endpoint split -- section 334's lesson: my batch is ONE block starting at x0=floor(sqrt Y);
 (b) x-adjacency: is the anticorrelation just two halves of one split region?
 (c) same-n vs different-n (post-hoc diagnostic);
 (d) injection calibration -> smallest detectable rho.
"""
import sys, os, math, json, random
_D=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_D, '..', 'h280'))
sys.path.insert(0, _D)
import numpy as np
from passlib import block_passages
from pairs import SEED, passages, within_k_perm

def farey(k, j):
    N = len(k); a, b = [], []
    for p in range(N):
        for q in range(p + 1, N):
            if k[p] != k[q] and abs(int(k[p])*int(j[q]) - int(k[q])*int(j[p])) == 1:
                a.append(p); b.append(q)
    return np.array(a, dtype=np.int64), np.array(b, dtype=np.int64)

def zscore(k, B, ia, ib, rng, nshuf=400):
    if len(ia) < 10: return None, None, None
    s = np.sign(B); obs = float((s[ia]*s[ib]).mean())
    nv = []
    for _ in range(nshuf):
        sp = np.sign(within_k_perm(k, B, rng)); nv.append(float((sp[ia]*sp[ib]).mean()))
    nv = np.array(nv); sd = nv.std(ddof=1)
    return obs, (float(nv.mean()), float(sd)), ((obs-nv.mean())/sd if sd > 1e-12 else None)

def run(Ys, tag):
    rng = np.random.default_rng(SEED+1)
    rows = []
    for Y in Ys:
        k, n, j, B, c0, d = passages(Y)
        xc = d['xc'][d['narrow']]
        X = d['X']
        ia, ib = farey(k, j)
        xr = np.argsort(np.argsort(xc))          # rank of each passage in x
        dx = np.abs(xr[ia] - xr[ib])
        # (a) endpoint split: pair entirely in first eighth of the block vs entirely outside
        frac = (xc - X) / X
        first = frac <= 0.125
        m_in = first[ia] & first[ib]; m_out = (~first[ia]) & (~first[ib])
        # also: drop the single first passage
        firstidx = int(np.argmin(xc)); m_nofirst = (ia != firstidx) & (ib != firstidx)
        # (b) x-adjacency
        m_adj = dx <= 5; m_far = dx > 5
        # (c) same n
        m_sn = n[ia] == n[ib]; m_dn = ~m_sn
        row = {"Y": int(Y), "n_pairs": int(len(ia)),
               "frac_xadj": float(m_adj.mean()), "frac_samen": float(m_sn.mean()),
               "n_first8": int(m_in.sum())}
        for nm, m in [("all", np.ones(len(ia), bool)), ("first8", m_in), ("rest", m_out),
                      ("nofirst", m_nofirst), ("xadj", m_adj), ("xfar", m_far),
                      ("samen", m_sn), ("diffn", m_dn)]:
            o, nn, z = zscore(k, B, ia[m], ib[m], rng)
            row[nm] = {"n": int(m.sum()), "rho_s": o, "z": z}
        rows.append(row)
        print(tag, Y, "xadj%%=%.3f samen%%=%.3f |" % (row['frac_xadj'], row['frac_samen']),
              " ".join("%s %s(%d)" % (nm, (round(row[nm]['rho_s'],4) if row[nm]['rho_s'] is not None else '--'), row[nm]['n'])
                       for nm in ["all","first8","rest","xadj","xfar","samen","diffn"]))
    return rows

def inject(Y, ps=(0.05,0.10,0.15,0.20,0.30), nshuf=400):
    """Impose a target sign agreement p along the Farey graph, measure the z it produces."""
    rng = np.random.default_rng(SEED+2)
    k, n, j, B, c0, d = passages(Y)
    ia, ib = farey(k, j)
    out = []
    for p in ps:
        zs, rs = [], []
        for rep in range(8):
            s = rng.choice([-1.0, 1.0], size=len(B))
            # propagate agreement along pairs with probability p (anti-agreement: s'=-s)
            order = rng.permutation(len(ia))
            for t in order:
                if rng.random() < p: s[ib[t]] = -s[ia[t]]
            Bi = np.abs(B) * s
            o, nn, z = zscore(k, Bi, ia, ib, rng, nshuf=nshuf)
            zs.append(z); rs.append(o)
        out.append({"p": p, "z_mean": float(np.mean(zs)), "z_min": float(np.min(zs)),
                    "rho_mean": float(np.mean(rs))})
        print("inject p=%.2f -> rho %.4f  z mean %.2f (min %.2f)" % (p, out[-1]['rho_mean'], out[-1]['z_mean'], out[-1]['z_min']))
    return out

if __name__ == "__main__":
    rnd = random.Random(SEED)
    Ys = [rnd.randrange(10**9, 12*10**8) for _ in range(12)] + [rnd.randrange(10**10, 12*10**9) for _ in range(12)]
    rows = run(Ys[12:], "ctl10")
    rows9 = run(Ys[:12], "ctl9")
    print("\n-- injection calibration at Y =", Ys[12], "--")
    inj = inject(Ys[12])
    json.dump({"rows10": rows, "rows9": rows9, "inject": inj}, open("control.json","w"), indent=1)
