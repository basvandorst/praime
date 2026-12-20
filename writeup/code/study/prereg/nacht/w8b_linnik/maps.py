import sys
NAMES = ['a^2', 't a', '(t+1) a', 't^2 a', 't^3 a', 'g a', 't^100 a']
def ratios(path):
    tot = [0.0] * 14
    for line in open(path):
        for p in line.split('|'):
            t = p.split()
            if t and t[0] == 'MAPS':
                for i, x in enumerate(t[1:]): tot[i] += float(x)
    return {NAMES[i]: tot[2 * i] / tot[2 * i + 1] for i in range(7)}
if __name__ == '__main__':
    for path in sys.argv[1:]:
        r = ratios(path)
        base = (r['g a'] + r['t^100 a']) / 2
        print(path, '  '.join(f"{k}: {v:.5f}" for k, v in r.items()), f" | base {base:.5f}; rel deficits t {1 - r['t a'] / base:.4f} t^2 {1 - r['t^2 a'] / base:.4f} t^3 {1 - r['t^3 a'] / base:.4f}; a^2 - base {r['a^2'] - base:+.5f}")
