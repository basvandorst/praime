import json, random
from gperiod_formula import formula_m, lcm
old = set(json.load(open('fixedg_periods2.json')))
rng = random.Random(9)
new = {}
while len(new) < 70:
    d = rng.randint(3, 12)
    ex = sorted(set([0, d] + [e for e in range(1, d) if rng.random() < 0.4]), reverse=True)
    if len(ex) % 2: continue
    key = ' '.join(map(str, ex))
    if key in old or key in new: continue
    oe, oo = formula_m(key)
    if -1 in oe | oo: continue
    L = lcm([x for x in oe | oo if x > 0])
    if 16 * L > 336: continue
    new[key] = L
olds = {}
for key in sorted(old):
    oe, oo = formula_m(key)
    L = lcm([x for x in oe | oo if x > 0])
    if L in (31, 35): olds[key] = L
json.dump({'new': new, 'old_long': olds}, open('hset.json', 'w'), indent=1)
from collections import Counter
print(len(new), Counter(new.values()), len(olds), olds)
