import json
d = json.load(open('fixedg_periods.json'))
for key in sorted(d):
    g = list(map(int, key.split()))
    for n in range(301, 601):
        print(n, ' '.join(map(str, g)))
