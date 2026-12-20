import sys, math
from analyze import parse, mdist
from checktrain import vr_pred
for D in range(13, 17):
    rows = parse(f'pred/model_{D}.txt')
    N = len(rows)
    print(f"D={D}: {N} prime moduli")
    print("   n     U          S1         S3         KT         ST      ST_fracG")
    for n in range(D, D + 9):
        vals = [sum(r[k + 'E'][n] for r in rows) / N for k in ('U', 'S1', 'S3', 'KT', 'ST')]
        g = sum(r['STGE'][n] for r in rows) / max(sum(r['STE'][n] for r in rows), 1e-300)
        if vals[-1] < 1e-4: break
        print(f"  {n:2d} " + ' '.join(f"{v:10.3f}" for v in vals) + f"   {g:.4f}")
    d = mdist(rows, 'LPST')
    mean = sum(n * v for n, v in d.items())
    print("   ST M distribution (expected number of moduli):", ', '.join(f"{n}: {v * N:.2f}" for n, v in sorted(d.items()) if v * N > 0.01), f"; mean M = {mean:.4f}")
    du = mdist(rows, 'LPU'); ds3 = mdist(rows, 'LPS3')
    print(f"   mean M under U {sum(n*v for n,v in du.items()):.4f}, S3 {sum(n*v for n,v in ds3.items()):.4f}")
    print(f"   Frobenius ST expectation (sum over moduli): {sum(r['FX'][0] for r in rows):.1f}")
    print("   VR predictions:", ', '.join(f"j{j}: {vr_pred(D, j):.5f}" for j in range(0, 7)))
