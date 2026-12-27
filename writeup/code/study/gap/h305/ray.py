import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
h = json.load(open('harm.json')); ho = json.load(open('heldout.json'))
rows = []
for b in h:
    med = b['med_T_hi']
    rows.append(dict(Y=b['Y'], median_over_floor=med, R_diag=b['R_diag'],
                     R_from_median=med ** 2 / math.log(2),
                     rel=b['R_diag'] / (med ** 2 / math.log(2))))
out = dict(inv_ln2=1 / math.log(2), rows=rows,
           note="If |T_m| is Rayleigh with median = sqrt(|N|), then E|T|^2 = |N|/ln2 = 1.4427|N|.")
print(json.dumps(out, indent=1))
json.dump(out, open('ray.json', 'w'), indent=1)
