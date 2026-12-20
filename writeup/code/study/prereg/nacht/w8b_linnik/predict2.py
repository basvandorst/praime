import math
from analyze import parse, mdist
from kt import I
A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063]
def vr_pred(D, j):
    k = D + j
    Ip = I(k) - (1 if j == 0 else 0)
    Phi = 2 ** D - 1
    if j <= 2: return 1 - Ip / Phi
    return 1 - Ip / Phi + I(k) / 2 ** k * (2 ** j - A[j])
for D, path in ((17, 'pred/model_17.txt'), (18, 'pred/model_18.txt')):
    rows = parse(path)
    N = len(rows)
    print(f"D={D}: {N} prime moduli")
    for n in range(D + 2, D + 9):
        st = sum(r['STE'][n] for r in rows) / N
        s3 = sum(r['S3E'][n] for r in rows) / N
        u = sum(r['UE'][n] for r in rows) / N
        g = sum(r['STGE'][n] for r in rows) / max(sum(r['STE'][n] for r in rows), 1e-300)
        if st < 1e-4: break
        print(f"  n={n} j={n - D}: ST {st:.3f} S3 {s3:.3f} U {u:.3f} ST_Gshare {g:.4f}")
    d = mdist(rows, 'LPST')
    print("  ST M distribution:", ', '.join(f"{n}: {v * N:.2f}" for n, v in sorted(d.items()) if v * N > 0.01), f"; mean {sum(n * v for n, v in d.items()):.4f}")
    print(f"  Frobenius ST expectation {sum(r['FX'][0] for r in rows):.1f}")
    print("  VR pred:", ', '.join(f"j{j} {vr_pred(D, j):.5f}" for j in range(0, 8)))
