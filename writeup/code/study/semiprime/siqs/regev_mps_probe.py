import numpy as np

def regev_mps_probe(N, primes=(2, 3, 5, 7), D=8):
    """
    Bouwt Regev's d-dimensionale rooster-toestand |psi_N> op [0, D)^d
    met prod b_j^{z_j} == 1 (mod N), berekent de exacte d-D QFT,
    en meet de Schmidt-rang (MPS bond dimension) over de (d/2 | d/2) snede!
    """
    d = len(primes)
    assert d % 2 == 0
    half = d // 2
    # Precompute machten b_j^z mod N
    pows = [[pow(b, z, N) for z in range(D)] for b in primes]

    # Bouw 2D-matrix M[left_idx, right_idx] = 1 iff prod_L * prod_R == 1 (mod N)
    side = D ** half
    prod_L = np.ones(side, dtype=np.int64)
    prod_R = np.ones(side, dtype=np.int64)
    for idx in range(side):
        tmp = idx
        pL, pR = 1, 1
        for j in range(half):
            z = tmp % D
            tmp //= D
            pL = (pL * pows[j][z]) % N
            pR = (pR * pows[half + j][z]) % N
        prod_L[idx] = pL
        prod_R[idx] = pR

    # Match prod_L[i] * prod_R[j] == 1 (mod N) <=> prod_R[j] == inv(prod_L[i]) mod N
    M = np.zeros((side, side), dtype=np.float64)
    for i in range(side):
        val = int(prod_L[i])
        if np.gcd(val, N) != 1:
            continue
        inv_val = pow(val, -1, N)
        M[i, prod_R == inv_val] = 1.0

    nnz = int(M.sum())
    if nnz == 0:
        return None
    M /= np.sqrt(nnz)

    # d-dimensionale QFT over (D, D, ..., D) -> behoudt exact de Schmidt-waarden!
    T = M.reshape([D] * d)
    T_fft = np.fft.fftn(T, norm="ortho")
    M_fft = T_fft.reshape(side, side)

    # Exacte SVD over de midden-snede -> MPS bond dimension chi!
    s = np.linalg.svd(M_fft, compute_uv=False)
    s2 = s ** 2
    chi_exact = int(np.sum(s > 1e-9))
    cum = np.cumsum(s2)
    chi_50 = int(np.searchsorted(cum, 0.50) + 1)
    chi_90 = int(np.searchsorted(cum, 0.90) + 1)
    ent_entropy = float(-np.sum(s2[s2 > 1e-15] * np.log2(s2[s2 > 1e-15])))

    # Check hoogste niet-triviale duale piek (k != (0,...,0))
    mag = np.abs(T_fft).copy()
    mag.flat[0] = 0.0
    top_peak = float(mag.max())
    return nnz, side, chi_exact, chi_50, chi_90, ent_entropy, top_peak

if __name__ == "__main__":
    print("=== EXPEDITIE 3: REGEV d-DIM ROOSTER-TOESTAND MPS-COMPRESSIBILITEIT (d=4, D=8) ===")
    print(f"{'N':>6s} | {'factoren':>9s} | {'|Lambda|':>8s} | {'max_chi':>7s} | {'chi_ex':>6s} | {'chi_50%':>7s} | {'chi_90%':>7s} | {'S_vN (bits)':>11s} | {'top_piek':>8s}")
    print("-" * 92)
    for p, q in [(5, 7), (7, 11), (11, 13), (17, 19), (29, 31), (41, 43), (59, 61)]:
        N = p * q
        res = regev_mps_probe(N, primes=(2, 3, 5, 7), D=8)
        nnz, side, cx, c50, c90, ent, pk = res
        print(f"{N:6d} | {p:3d} * {q:<3d} | {nnz:8d} | {side:7d} | {cx:6d} | {c50:7d} | {c90:7d} | {ent:11.3f} | {pk:8.4f}")
