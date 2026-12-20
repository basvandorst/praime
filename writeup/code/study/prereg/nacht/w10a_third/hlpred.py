import sys
from cum import load_obs, load_st
W = '/home/bas/tien-experimenten/nacht/w8b_linnik/'
stc = {}
for path in sys.argv[1:]:
    rows = load_obs(path)
    D = next(iter(rows.values()))[0]
    if D not in stc:
        stc[D] = load_st(W + (f'train/irr_{D}.txt' if D == 12 else f'pred/model_{D}.txt.gz'))
    st = stc[D]
    ks = sorted(next(iter(rows.values()))[1].keys())
    out = []
    for k in ks:
        j = k - D
        if j < 3 or j > 6: continue
        em = sum(r[1][k][0] for r in rows.values()) / len(rows)
        es = sum(st[m][k] for m in rows) / len(rows)
        out.append(f"j{j} E_model {em:.3f} ST_same {es:.3f} d_model {1-em/es:+.4f}")
    print(path, len(rows), ' | '.join(out))
