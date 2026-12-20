import sys, math
from analyze import parse
A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063, 12.0063, 13.0063]
for path in sys.argv[1:]:
    rows = [r for r in parse(path) if r['M'] > 0]
    D = rows[0]['D']
    out = []
    for j in range(0, 9):
        k = D + j
        v = [r['VRE'][k] for r in rows if k in r['VRE'] and r['VRE'][k] == r['VRE'][k]]
        if len(v) < 0.9 * len(rows): break
        mu = sum(v) / len(v); sd = math.sqrt(sum((x - mu) ** 2 for x in v) / max(len(v) - 1, 1))
        pred = 1 - A[j] / k
        out.append(f"j{j}: {mu:.4f} pred {pred:.4f} d={mu - pred:+.4f} sd {sd:.4f} z={(mu - pred) / max(sd / math.sqrt(len(v) / 2), 1e-12):+.1f}")
    print(path, len(rows)); print('   ' + '\n   '.join(out))
