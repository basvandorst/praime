"""Orientation test: pairs with b >= a only (a multiplies q). Same N for both variants."""
import random, sys
import harvey
rng = random.Random(11)
rows = {False: [0, 0, 0], True: [0, 0, 0]}
cases = []
for D in (14, 16, 18, 20):
    for kind in ('balanced', 'unbal'):
        for _ in range(6):
            cases.append(harvey.make_N(D, kind, rng))
for N in cases:
    for orient in (False, True):
        harvey.ORIENT = orient
        p, how, c = harvey.factor_harvey(N, c=0.25, cm=2)
        ok = p is not None and N % p == 0 and 1 < p < N
        el = c['baby'] + c['giant'] + c['pairs'] + c['strassen_points']
        rows[orient][0] += ok; rows[orient][1] += el / N ** 0.2; rows[orient][2] += (c['giant'] + c['pairs']) / N ** 0.2
        print(f'#CASE{int(orient)}', N, p, how.split()[0], round(el / N ** 0.2, 2), flush=True)
n = len(cases)
for o in (False, True):
    print(f'orient={o}: success {rows[o][0]}/{n}, mean elements/N^0.2 {rows[o][1]/n:.2f}, '
          f'giant+pairs/N^0.2 {rows[o][2]/n:.2f}')
