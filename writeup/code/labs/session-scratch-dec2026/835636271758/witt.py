import cmath
import math
import time

def eval_poly_mod(coeffs, u, mod):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * u + c) % mod
    return acc

def deriv_poly(coeffs):
    return [j * coeffs[j] for j in range(1, len(coeffs))]

def lift_roots_mod_2r(d_coeffs, ell, r):
    roots = [0]
    for bit in range(r):
        mod = 1 << (bit + 1)
        step = 1 << bit
        nxt = []
        for u in roots:
            if (eval_poly_mod(d_coeffs, u, mod) + ell) % mod == 0:
                nxt.append(u)
            u2 = u + step
            if (eval_poly_mod(d_coeffs, u2, mod) + ell) % mod == 0:
                nxt.append(u2)
        roots = nxt
        if not roots:
            break
    return roots

def witt_hensel_complete_sum(coeffs, ell, r):
    m = 1 << r
    q = 1 << (2 * r)
    d_coeffs = deriv_poly(coeffs)
    roots = lift_roots_mod_2r(d_coeffs, ell, r)
    two_pi_over_q = 2.0 * math.pi / q
    total = 0j
    for u0 in roots:
        phase = (eval_poly_mod(coeffs, u0, q) + ell * u0) % q
        total += cmath.exp(1j * two_pi_over_q * phase)
    return m * total

def dirichlet_kernel(Delta, theta):
    frac = theta - round(theta)
    if abs(frac) < 1e-13:
        return complex(Delta, 0.0)
    return (1.0 - cmath.exp(2j * math.pi * Delta * theta)) / (1.0 - cmath.exp(2j * math.pi * theta))

def hann_hat(ell, Delta, q):
    t0 = -ell / q
    return (
        0.5 * dirichlet_kernel(Delta, t0)
        - 0.25 * dirichlet_kernel(Delta, t0 + 1.0 / Delta)
        - 0.25 * dirichlet_kernel(Delta, t0 - 1.0 / Delta)
    )

def witt_hensel_incomplete_sum(coeffs, Delta, r, L_mult=16):
    q = 1 << (2 * r)
    L = max(12, int(L_mult * (q / Delta)))
    total = 0j
    for ell in range(-L, L + 1):
        wh = hann_hat(ell, Delta, q)
        if abs(wh) < 1e-12:
            continue
        total += wh * witt_hensel_complete_sum(coeffs, ell, r)
    return total / q, 2 * L + 1

def brute_complete_sum(coeffs, r):
    q = 1 << (2 * r)
    two_pi_over_q = 2.0 * math.pi / q
    return sum(cmath.exp(1j * two_pi_over_q * eval_poly_mod(coeffs, u, q)) for u in range(q))

def brute_incomplete_sum(coeffs, Delta, r):
    q = 1 << (2 * r)
    two_pi_over_q = 2.0 * math.pi / q
    inv_D = 2.0 * math.pi / Delta
    total = 0j
    for u in range(Delta):
        w = 0.5 * (1.0 - math.cos(inv_D * u))
        total += w * cmath.exp(1j * two_pi_over_q * eval_poly_mod(coeffs, u, q))
    return total

if __name__ == "__main__":
    r = 10
    q = 1 << (2 * r)
    Delta = 250000
    tests = [
        ("Kubisch (k=3): 7u^3 + 5u^2 + 3u",           [0, 3, 5, 7]),
        ("5e-graads (k=5): 3u^5 + 11u^3 + 5u^2 + 7u", [0, 7, 5, 11, 0, 3]),
    ]
    print(f"=== 1-SHOT UNIFIED WITT-HENSEL GRAAD-k ENGINE (q = 2^{2*r} = {q:,}) ===\n")
    for name, coeffs in tests:
        print(f"--- {name} ---")
        t0 = time.time()
        val_wh = witt_hensel_complete_sum(coeffs, 0, r)
        dt_wh = time.time() - t0
        t0 = time.time()
        val_bf = brute_complete_sum(coeffs, r)
        dt_bf = time.time() - t0
        err = abs(val_wh - val_bf)
        print(f"  [Compleet, {q:,} termen]")
        print(f"    Brute Force: {val_bf.real:+11.4f}{val_bf.imag:+11.4f}j | tijd = {dt_bf:.4f}s")
        print(f"    Witt-Hensel: {val_wh.real:+11.4f}{val_wh.imag:+11.4f}j | tijd = {dt_wh:.6f}s")
        print(f"    -> Exacte fout = {err:.2e} | VERSNELLING = {dt_bf / max(1e-7, dt_wh):,.0f}x!!")
        t0 = time.time()
        inc_wh, n_freqs = witt_hensel_incomplete_sum(coeffs, Delta, r, L_mult=18)
        dt_iwh = time.time() - t0
        t0 = time.time()
        inc_bf = brute_incomplete_sum(coeffs, Delta, r)
        dt_ibf = time.time() - t0
        rel_err = abs(inc_wh - inc_bf) / max(1e-12, abs(inc_bf))
        print(f"  [Onvolledig, Delta = {Delta:,} termen, slechts {n_freqs} Witt-Hensel frequenties]")
        print(f"    Brute Force: {inc_bf.real:+11.4f}{inc_bf.imag:+11.4f}j | tijd = {dt_ibf:.4f}s")
        print(f"    Witt-Hensel: {inc_wh.real:+11.4f}{inc_wh.imag:+11.4f}j | tijd = {dt_iwh:.5f}s")
        print(f"    -> Rel. fout = {rel_err:.2e} | VERSNELLING = {dt_ibf / max(1e-7, dt_iwh):,.1f}x!\n")
