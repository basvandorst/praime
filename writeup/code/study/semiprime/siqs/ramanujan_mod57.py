# ==============================================================================
# KLASSE 1 LAB: MOD-5 & MOD-7 RAMANUJAN-COMPRESSIE + 2E-LAAGS ONTDEKKING OP F_5
# ==============================================================================
def sigma_k(n, k):
    s = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            s += d ** k
            if d * d != n:
                s += (n // d) ** k
        d += 1
    return s

def poly_mul_modp(A, B, p, lim):
    C = [0] * lim
    for i in range(lim):
        ai = A[i]
        if ai:
            for j in range(lim - i):
                C[i + j] = (C[i + j] + ai * B[j]) % p
    return C

def theta_op(A, p):
    return [(n * A[n]) % p for n in range(len(A))]

def nullspace_mod_p(cols, p):
    """Vindt exacte niet-triviale lineaire relaties tussen kolommen over F_p."""
    n_cols = len(cols)
    n_rows = len(cols[0])
    # Transponeer naar rijen van lengte n_cols
    M = [[cols[c][r] % p for c in range(n_cols)] for r in range(n_rows)]
    piv_cols = []
    row = 0
    for c in range(n_cols):
        piv = -1
        for r in range(row, n_rows):
            if M[r][c] != 0:
                piv = r; break
        if piv < 0:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = pow(M[row][c], -1, p)
        M[row] = [(x * inv) % p for x in M[row]]
        for r in range(n_rows):
            if r != row and M[r][c] != 0:
                fac = M[r][c]
                M[r] = [(M[r][j] - fac * M[row][j]) % p for j in range(n_cols)]
        piv_cols.append((row, c))
        row += 1

    piv_set = {c for _, c in piv_cols}
    free_cols = [c for c in range(n_cols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * n_cols
        vec[fc] = 1
        for r, pc in piv_cols:
            vec[pc] = (-M[r][fc]) % p
        basis.append(vec)
    return basis

if __name__ == "__main__":
    LIM = 260
    # 1) Verifieer Mod-5 Riccati-compressie: E_2(q) == (1 + q F_5(q^5)) / (1 - q F_5(q^5))
    E2_5 = [1] + [sigma_k(n, 1) % 5 for n in range(1, LIM)]
    u = [0] * LIM
    b = [2] + E2_5[1:]
    for n in range(1, LIM):
        s = sum(b[k] * u[n - k] for k in range(1, n)) % 5
        u[n] = ((E2_5[n] - s) * 3) % 5

    bad = [n for n in range(LIM) if (n % 5 != 1) and u[n] != 0]
    F5 = [u[5 * k + 1] for k in range((LIM - 1) // 5)]
    print(f"=== STELLING 1 (MOD 5): u(q) = q * F_5(q^5) tot q^{LIM-1} ===")
    print(f"  Aantal fouten buiten n == 1 (mod 5): {len(bad)}  ({'100% EXACT!' if not bad else 'FOUT'})")
    print(f"  Eerste 25 termen van F_5(q) mod 5: {F5[:25]}")

    # 2) Verifieer Mod-7 Kubische Compressie: E_2 == E_4^2 en q*E_4' == 5*(E_4^3 - 1)
    E2_7 = [1] + [(4 * sigma_k(n, 1)) % 7 for n in range(1, LIM)]
    E4_7 = [1] + [(2 * sigma_k(n, 3)) % 7 for n in range(1, LIM)]
    E4_sq = poly_mul_modp(E4_7, E4_7, 7, LIM)
    E4_cu = poly_mul_modp(E4_sq, E4_7, 7, LIM)
    lhs7 = theta_op(E4_7, 7)
    rhs7 = [(5 * (E4_cu[n] - (1 if n == 0 else 0))) % 7 for n in range(LIM)]
    print(f"\n=== STELLING 2 (MOD 7): E_2 == E_4^2 & q*E_4' == 5*(E_4^3 - 1) tot q^{LIM-1} ===")
    print(f"  E_2 == E_4^2 (mod 7):           {'100% EXACT!' if E2_7 == E4_sq else 'FOUT'}")
    print(f"  q*E_4' == 5*(E_4^3 - 1) (mod 7): {'100% EXACT!' if lhs7 == rhs7 else 'FOUT'}")

    # 3) ONTDEKKINGS-PROBE: Zoek een 2e-laags vergelijking voor F_5(q) over F_5!
    L = len(F5)
    ones = [1] + [0] * (L - 1)
    F2 = poly_mul_modp(F5, F5, 5, L)
    F3 = poly_mul_modp(F2, F5, 5, L)
    F4 = poly_mul_modp(F3, F5, 5, L)
    dF = theta_op(F5, 5)
    d2F = theta_op(dF, 5)
    FdF = poly_mul_modp(F5, dF, 5, L)
    F2dF = poly_mul_modp(F2, dF, 5, L)
    qF = [0] + F5[:-1]
    qF2 = [0] + F2[:-1]
    qF3 = [0] + F3[:-1]
    qdF = [0] + dF[:-1]
    qFdF = [0] + FdF[:-1]

    names = ["1", "F", "F^2", "F^3", "F^4", "qF'", "q^2F''", "F*qF'", "F^2*qF'",
             "q*F", "q*F^2", "q*F^3", "q*(qF')", "q*(F*qF')"]
    cols  = [ones, F5, F2, F3, F4, dF, d2F, FdF, F2dF, qF, qF2, qF3, qdF, qFdF]

    # Gebruik rijen 0..L-1 (51 vergelijkingen voor 14 onbekenden -> nul kans op toeval!)
    rels = nullspace_mod_p(cols, 5)
    print(f"\n=== 2E-LAAGS VERGELIJKINGSZOEKER OP F_5(q) ({L} rijen, {len(cols)} termen) ===")
    if not rels:
        print("  Geen lage-graads autonome ODE in F_5 alleen -> test koppeling met q^5 / E_2(q)!")
    else:
        for vec in rels:
            terms = [f"{c}*{nm}" for c, nm in zip(vec, names) if c != 0]
            print("  GEVONDEN RELATIE (mod 5):  " + " + ".join(terms) + " == 0 !!")

    # Extra check: hoe verhoudt F_5(q) zich tot E_2(q) zelf? (Verhouding F_5(q) vs E_2(q)!)
    E2_short = E2_5[:L]
    cols2 = [ones, F5, F2, E2_short, poly_mul_modp(F5, E2_short, 5, L),
             dF, theta_op(E2_short, 5), qF, [0] + E2_short[:-1]]
    names2 = ["1", "F5", "F5^2", "E2", "F5*E2", "qF5'", "qE2'", "q*F5", "q*E2"]
    rels2 = nullspace_mod_p(cols2, 5)
    print(f"\n=== KOPPELINGS-PROBE TUSSEN F_5(q) EN E_2(q) MOD 5 ===")
    if not rels2:
        print("  Geen directe bilineaire relatie tussen F_5(q) en E_2(q) op graad <= 2.")
    else:
        for vec in rels2:
            terms = [f"{c}*{nm}" for c, nm in zip(vec, names2) if c != 0]
            print("  GEVONDEN KOPPELING (mod 5): " + " + ".join(terms) + " == 0 !!")
