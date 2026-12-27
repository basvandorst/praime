import json, sys
sys.path.insert(0, '.')
from mech import mech
Y = 3656614969839
mm = mech(Y, 193, 2000)
print(json.dumps({k: v for k, v in mm.items() if k not in ('mediant_top',)}, indent=1))
json.dump(mm, open('heldout_mech.json','w'), indent=1)
