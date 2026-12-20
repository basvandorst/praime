import json
h = json.load(open('hset.json'))
for key in sorted(h['new']):
    for n in range(60, 701):
        print(n, key)
for key in sorted(h['old_long']):
    for n in range(601, 901):
        print(n, key)
