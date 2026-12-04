"""Puzzle 698 validation: complete, exact solution of the whole problem.

A candidate N is a zero-free number whose digits are all distinct, so its
digits form a subset of {1,...,9} and the digit count D satisfies 2 <= D <= 9.
For the D! permutations of N's digits we form S = sum of the D!(D!-1)/2
absolute differences of every two permutations, and report N iff N | S.

S depends only on the SET of digits, not on which permutation N is, so for each
digit set we compute S once and test every permutation of it as a candidate N.

Run: python3 p698_check.py
Needs sympy for isprime/factorint; the arithmetic itself is plain integers.
"""
from itertools import combinations, permutations
from sympy import isprime, factorint


def perms_values(digs):
    vals = []
    for p in permutations(digs):
        v = 0
        for d in p:
            v = v * 10 + d
        vals.append(v)
    return vals


def S_sort(vals):
    """Sum of all pairwise |differences| via the sorted-rank formula:
    sum_{i<j}|v_i-v_j| = sum_r (2r-K-1) v_(r), r=1..K."""
    v = sorted(vals)
    K = len(v)
    return sum((2 * (r + 1) - K - 1) * v[r] for r in range(K))


def S_naive(vals):
    """Sum of all pairwise |differences| directly (O(K^2))."""
    s = 0
    n = len(vals)
    for i in range(n):
        vi = vals[i]
        for j in range(i + 1, n):
            s += abs(vi - vals[j])
    return s


def all_solutions(verify_naive_upto=6):
    sols = []  # (D, N, S, S//N)
    for D in range(2, 10):
        for combo in combinations(range(1, 10), D):
            vals = perms_values(combo)
            S = S_sort(vals)
            if D <= verify_naive_upto:
                assert S == S_naive(vals), ("S mismatch", combo)
            for v in set(vals):
                if S % v == 0:
                    sols.append((D, v, S, S // v))
    return sorted(sols)


def main():
    sols = all_solutions()
    # Published table (Rivera + Resta/Devesh/Vantieghem):
    expected = {
        3: [129, 172, 258, 387],
        4: [1287, 6981, 8592],
        6: [312954, 462153],
        7: [1943568],
    }
    byD = {}
    for D, N, S, q in sols:
        byD.setdefault(D, []).append(N)
    for D in range(2, 10):
        got = sorted(byD.get(D, []))
        exp = sorted(expected.get(D, []))
        assert got == exp, (D, got, exp)
        print("D=%d: %s" % (D, got if got else "(none)"))

    print("\nAll solutions, with N | S confirmed and N factored:")
    for D, N, S, q in sols:
        assert S % N == 0
        print("  D=%d  N=%-8d  S=%-14d  S/N=%-9d  N=%s  prime=%s"
              % (D, N, S, q, dict(factorint(N)), isprime(N)))

    anyprime = any(isprime(N) for _, N, _, _ in sols)
    print("\nAny prime N among ALL solutions (D=2..9, complete):", anyprime)
    # Every solution is even or a multiple of 3 -> never prime (> 3, >=3 digits).
    assert all((N % 2 == 0) or (N % 3 == 0) for _, N, _, _ in sols)
    assert not anyprime
    print("Q2 ANSWER: no prime N exists (complete exhaustion of the finite domain).")


if __name__ == "__main__":
    main()
