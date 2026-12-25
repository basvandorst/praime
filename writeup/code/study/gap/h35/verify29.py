import sys, json, time
from lib29 import window_stats
Gn = sys.argv[1]; rs = [int(v) for v in sys.argv[2:]]
Gbits = [int(ch) for ch in Gn[::-1]]
pred = json.load(open('pred.json'))
res = []
for r in rs:
    t0 = time.time()
    N, PP, IRR, bad = window_stats(r, Gbits)
    pN = pred[f'{Gn}_N']['ext'][r - 1]; pP = pred[f'{Gn}_PP']['ext'][r - 1]
    row = dict(r=r, N=N, N_pred=pN, PP=PP, PP_pred=pP, IRR=IRR, bad=bad, parity_ok=((N // 2) % 2 == PP % 2), sec=round(time.time() - t0, 1))
    res.append(row); print(Gn, row, flush=True)
    json.dump(res, open(f'verify_{Gn}.json', 'w'))
