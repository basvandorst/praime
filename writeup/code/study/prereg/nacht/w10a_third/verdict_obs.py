W = '/home/bas/tien-experimenten/nacht/w8b_linnik/'
from cum import load_st
for D, path in ((15, 'test/irr_15.txt'), (16, 'test/irr_16.txt'), (17, 'test2/irr_17.txt')):
    st = load_st(W + f'pred/model_{D}.txt.gz')
    obs = {}
    for line in open(W + path):
        parts = line.split('|')
        m = int(parts[0].split()[0])
        for p in parts[1:]:
            t = p.split()
            if t[0] == 'obs':
                obs[m] = {D - 1 + i: float(x) for i, x in enumerate(t[1:])}
    ms = [m for m in obs if m in st]
    out = []
    for j in range(3, 7):
        k = D + j
        eo = sum(obs[m][k] for m in ms) / len(ms)
        es = sum(st[m][k] for m in ms) / len(ms)
        out.append(f"j{j} obs {eo:.3f} ST {es:.3f} d {1-eo/es:.4f}")
    print(D, len(obs), len(ms), ' | '.join(out))
