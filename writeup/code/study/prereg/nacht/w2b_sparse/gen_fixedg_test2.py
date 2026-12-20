import json
d = json.load(open('fixedg_periods2.json'))
for key in sorted(d):
    if d[key]['P'] is None: continue
    g = list(map(int, key.split()))
    for n in range(601, 901):
        print(n, ' '.join(map(str, g)))
