import sys, math
from analyze import parse, sigma
DELTA = [1.0, 2.0, 0.6685, 1.337, 1.0082, 0.9058, 1.0978, 0.974, 1.015]
def load(path):
    out = []
    for line in open(path):
        parts = line.split('|')
        d = {}
        for p in parts[1:]:
            t = p.split()
            d[t[0]] = t[1:]
        h = parts[0].split()
        out.append((int(h[0]), int(h[1]), int(h[4]), [float(x) for x in d['CV']], [float(x) for x in d['SKEW']]))
    return out
def main():
  for path in sys.argv[1:]:
      rows = load(path)
      D = rows[0][1]
      idx = 0
      res = {}
      for k in range(D, D + 7):
          for k2 in range(k + 1, D + 8):
              vals = [r[3][idx] for r in rows if r[3][idx] == r[3][idx]]
              idx += 1
              if len(vals) < len(rows): continue
              mu = sum(vals) / len(vals)
              sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / (len(vals) - 1))
              res[(k - D, k2 - D)] = (mu, sd / math.sqrt(len(vals) / 2))
      print(path, ' '.join(f"({a},{b}):{m:+.3f}/{-DELTA[b]:+.3f}" for (a, b), (m, se) in sorted(res.items())))
      print('   max |obs+delta|', max(abs(m + DELTA[b]) for (a, b), (m, se) in res.items()), ' max se', max(se for m, se in res.values()))

if __name__ == '__main__':
    main()
