from hist import *
from bm import bm
H = load("hist_all.txt")
ns = range(1, 25)
def seq(kind, f):
    return [sum(v * f(w, b) for (w, b), v in H[n][kind].items()) for n in ns]
rs = lambda w, b: (-1) ** b
for name, kind, f in [("muRS", "M", rs), ("irrRS", "I", rs), ("S_RS", "S", rs),
                      ("mu w mod4 real(i^w)", "M", lambda w, b: [1, 0, -1, 0][w % 4]),
                      ("mu w mod4 imag", "M", lambda w, b: [0, 1, 0, -1][w % 4]),
                      ("mu runs parity", "M", lambda w, b: (-1) ** (w - b)),
                      ("irr i^w imag", "I", lambda w, b: [0, 1, 0, -1][w % 4])]:
    s = seq(kind, f)
    L, C = bm(s)
    print(name, s)
    print("   BM order", L, "of max", len(s) // 2)
