"""Idea 38 item 4, follow-ups, all exact:
(a) is the FULL Hessian determinant of theta_n constant (planar-type condition)?
(b) are all nonzero directional derivatives D_h theta balanced? (equivalent to bent)
(c) is theta_n restricted to b_1 = beta bent in (b_2..b_{n-1})?  (the induction step)"""
import numpy as np, json, sys
from bent import field, theta_all, walsh_counts

def restricted_bent(q, n, beta, tab):
    """theta_n(beta, b_2..b_{n-1}, b_n) with b_n dropped: bent in the n-2 middle variables?"""
    p = tab[0]
    th, B = theta_all(q, n, tab)
    m = n - 2
    if m < 1: return None
    N = q**n
    sel = (B[0] == beta) & (B[n-1] == 0)          # b_1 = beta, b_n = 0
    idx = np.where(sel)[0]
    # index the middle variables b_2..b_{n-1}
    mid = np.zeros(len(idx), dtype=np.int64)
    for j in range(1, n-1):
        mid += B[j][idx] * q**(j-1)
    order = np.argsort(mid)
    vals = th[idx][order]
    assert len(vals) == q**m
    TR = tab[5]
    C = np.zeros((q**m, p), dtype=np.int64)
    C[np.arange(q**m), TR[vals]] = 1
    TRMUL = TR[tab[3]]
    state = C
    for j in range(m):
        state = state.reshape(q**(m-1-j), q, q**j, p)
        new = np.zeros_like(state)
        for yj in range(q):
            for bj in range(q):
                new[:, yj, :, :] += np.roll(state[:, bj, :, :], TRMUL[bj, yj], axis=-1)
        state = new.reshape(q**m, p)
    A = np.stack([np.einsum('yr,yr->y', state, np.roll(state, -d, axis=1)) for d in range(p)], axis=1)
    mods = A[:, 0] - A[:, 1]
    const = np.all(A[:, 1:] == A[:, 1:2]) if p > 2 else True
    return bool(const and np.all(mods == q**m)), int(mods.min()), int(mods.max()), q**m

def derivs_balanced(q, n, tab):
    """D_h theta balanced for every h != 0?"""
    p, k, ADD, MUL, NEG, TR = tab
    th, B = theta_all(q, n, tab)
    N = q**n
    worst = None
    for h in range(1, N):
        hd = [((h // q**j) % q) for j in range(n)]
        shift = np.zeros(N, dtype=np.int64)
        for j in range(n):
            shift = shift + ((np.arange(N) // q**j) % q)   # placeholder, replaced below
        # build index of b+h in F_q^n coordinates
        tgt = np.zeros(N, dtype=np.int64)
        for j in range(n):
            tgt += ADD[B[j], hd[j]] * q**j
        D = ADD[th[tgt], NEG[th]]
        cnt = np.bincount(D, minlength=q)
        bal = cnt.min() == cnt.max() == q**(n-1)
        if not bal:
            worst = (h, int(cnt.min()), int(cnt.max()))
            break
    return worst is None, worst

if __name__ == "__main__":
    out = {}
    for (q, n) in [(3,3),(3,4),(3,5),(5,3),(5,4),(7,3),(9,3)]:
        tab = field(q)
        res = {}
        if n >= 3:
            rb = [restricted_bent(q, n, beta, tab) for beta in range(q)]
            res['restricted_bent_all_beta'] = all(r[0] for r in rb)
            res['restricted_detail'] = [list(r) for r in rb[:3]]
        ok, worst = derivs_balanced(q, n, tab)
        res['all_derivs_balanced'] = ok
        res['first_unbalanced'] = worst
        out[f"{q},{n}"] = res
        print(f"q={q} n={n}: restricted-bent in all beta = {res.get('restricted_bent_all_beta')}, "
              f"all D_h balanced = {ok} {worst if worst else ''}", flush=True)
    json.dump(out, open('deriv.json','w'), indent=1)
