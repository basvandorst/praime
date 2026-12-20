import sys, json
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x30_gaps/src')
from lib30 import read_counts
D = '/home/bas/tien-experimenten/nacht/x30_gaps/'
pred = json.load(open(D + 'data/pred_frozen.json'))
for w in ['2e17', '7e18', '1.5e19']:
    H, J, C = read_counts(D + f'data/blind_{w}.txt')
    N = sum(H)
    nt = sum(r[4] for r in C)
    p = [h / N for h in H]
    ind = sum(x * x for x in p)
    eq = sum(r[10] for r in C) / nt
    print(f'{w}: eq/independent data {eq/ind:.4f}', end='  ')
    for m in ['HLc2003', 'NAIVE']:
        f = pred[w][m]['f']
        print(f"{m} {pred[w][m]['eq']/sum(x*x for x in f):.4f}", end='  ')
    print()
    for a, b in [(6, 6), (2, 4), (4, 2), (2, 6), (6, 12), (12, 12), (30, 30), (2, 10), (10, 2), (6, 30)]:
        Rd = J[a, b] / nt / (p[a] * p[b])
        k = f'{a},{b}'
        vals = []
        for m in ['HLc2003', 'NAIVE', 'HLc113']:
            pm = pred[w][m]
            vals.append(pm['F'][k] / (pm['f'][a] * pm['f'][b]))
        print(f'   R({a},{b}) data {Rd:.4f} (+-{1/J[a,b]**0.5:.4f})  HLc2003 {vals[0]:.4f}  NAIVE {vals[1]:.4f}  HLc113 {vals[2]:.4f}')
