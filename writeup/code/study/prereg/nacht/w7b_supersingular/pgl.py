import sys
sys.dont_write_bytecode = True
from eng import pmul, deg
def compose(P, num, den):
    d = deg(P)
    res = 0
    pn = [1]
    for _ in range(d):
        pn.append(pmul(pn[-1], num))
    pd = [1]
    for _ in range(d):
        pd.append(pmul(pd[-1], den))
    for i in range(d + 1):
        if (P >> i) & 1:
            res ^= pmul(pn[i], pd[d - i])
    while res and res & 1 == 0 and False:
        res >>= 1
    return res
MAPS = {'t+1': (3, 1), '1/t': (1, 2), 't/(t+1)': (2, 3), '1/(t+1)': (1, 3), '(t+1)/t': (3, 2)}
def stabilizer(P):
    out = []
    for name, (num, den) in MAPS.items():
        Q = compose(P, num, den)
        if Q == P:
            out.append(name)
    return out
