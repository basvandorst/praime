import sys, json; sys.path.insert(0, '.')
import hn_closed as H
cmap = {tuple(int(x) for x in k.strip('()').split(',')): v for k, v in json.load(open(H.D + 'h13_coeffs.json')).items()}
for ab in sorted(cmap):
    a, b = ab; jk = (a - b, b + 3)
    have = sorted(H.sieg.get(jk, {}).keys())
    print(ab, 'Siegel (j,k) =', jk, 'traces at q up to', have[-1] if have else None, '| 97 in:', 97 in H.sieg.get(jk, {}), '101 in:', 101 in H.sieg.get(jk, {}),
          '| E_closed(97) == data:', H.E_closed(a, b, 97) == int(H.W.Es['%d,%d' % ab]['97']) if '97' in H.W.Es['%d,%d' % ab] else 'no data', '| json has 101:', '101' in H.W.Es['%d,%d' % ab])
