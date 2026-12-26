import math
from common import hull_edges
for Y in (1000003, 10000019):
    hull, edges = hull_edges(Y); Y1 = Y + 1
    for i in range(len(hull) - 1):
        xi, yi = hull[i]; qe, pe, ke, _ = edges[i]
        if qe * yi - pe * xi < 0: print(Y, "vertex index", i, "x", xi, "band start", int(Y ** 0.41) + 1, "edge", (qe, pe, ke))
