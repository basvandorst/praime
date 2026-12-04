"""Puzzle 440 validation.

Claim to study: if sigma(n) = 2n - 1 then n is a power of 2.
Such n are the "almost perfect" (least deficient) numbers; whether any exist
other than powers of 2 is a classical open problem.

Key narrowing used by the write-up: sigma(n) = 2n - 1 is ODD, and sigma(n) is
odd iff n is a square or twice a square (every odd prime occurs to an even
power). So the only candidates are squares and twice-squares, which are sparse.

This script enumerates those candidates up to 1e10 and checks sigma(n)=2n-1,
confirming the only solutions are powers of two.

Run: python3 p440_check.py   (uses sympy.divisor_sigma)
"""
from sympy import divisor_sigma

N = 10**10


def main():
    cands = set()
    m = 1
    while m * m <= N:
        cands.add(m * m)
        if 2 * m * m <= N:
            cands.add(2 * m * m)
        m += 1
    sols = [n for n in sorted(cands) if divisor_sigma(n) == 2 * n - 1]

    def is_pow2(n):
        return n & (n - 1) == 0

    print("solutions of sigma(n) = 2n-1 up to 1e10:", len(sols))
    print("every solution a power of two:", all(is_pow2(n) for n in sols))
    print("non-power-of-2 solutions:", [n for n in sols if not is_pow2(n)])
    assert all(is_pow2(n) for n in sols)
    # the known family really works
    for k in range(0, 34):
        assert divisor_sigma(2**k) == 2 * 2**k - 1
    print("OK: 2^k are solutions; no other solution <= 1e10.")


if __name__ == "__main__":
    main()
