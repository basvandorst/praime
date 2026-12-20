import sys, math
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import *

def windows():
    d = parse_pairs(f"{BASE}/data/known_0_1e9_b1e8.txt")
    byb = {x["boundary"]: x for x in d}
    yield "[1e8,2e8]", 1.5e8, diff(byb[200000000], byb[100000000])
    yield "[5e8,6e8]", 5.5e8, diff(byb[600000000], byb[500000000])
    d = parse_pairs(f"{BASE}/data/known_0_1e10.txt")
    byb = {x["boundary"]: x for x in d}
    yield "[1e9,2e9]", 1.5e9, diff(byb[2000000000], byb[1000000000])
    yield "[5e9,6e9]", 5.5e9, diff(byb[6000000000], byb[5000000000])
    yield "[1e11,1.1e11]", 1.05e11, diff(parse_pairs(f"{BASE}/data/known_1e11_w1e10.txt")[-1], None)
    yield "[1e12,1.01e12]", 1.005e12, diff(parse_pairs(f"{BASE}/data/known_1e12_w1e10.txt")[-1], None)

