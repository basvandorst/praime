"""Puzzle 471 validation.

Q1 (Seidov): are 5, 235, 72335 the only n such that n AND n^2 use only the prime
digits {2,3,5,7}?   {5,235,72335}^2 = {25, 55225, 5232352225}.

Method.  Every digit of n must be in {2,3,5,7}, and the low k digits of n^2 depend
only on n mod 10^k.  So we grow candidate n from the right: a length-k "valid
suffix" is a string over {2,3,5,7} whose square's last k digits are all in
{2,3,5,7}.  Every solution of length d is a valid suffix of length d, so
enumerating all valid suffixes up to length L and testing the FULL square is a
COMPLETE search over all n with at most L digits.

Result.
  * Complete to L digits: the only solutions are 5, 235, 72335.
  * The valid-suffix count T_d grows like alpha^d with alpha ~ 1.646 (so the tail
    of n^2 can always be kept prime -- these are the near-miss families).  The
    ~(d-1) leading digits of n^2 are uncontrolled, each prime with prob 0.4, so the
    expected number of d-digit solutions is ~ T_d * 0.4^(d-1) ~ 0.66^d: convergent.
    Expected solutions beyond d=5 is ~0.49 and falls geometrically -> almost
    certainly 5, 235, 72335 are the only ones.

    (ulimit -v 3000000; python3 p471_check.py 22)     # L = max digits (default 22)
"""
import sys

PD = set('2357')


def allprime(s):
    return all(c in PD for c in s)


def main():
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 22

    # the three published solutions
    for n in (5, 235, 72335):
        assert allprime(str(n)) and allprime(str(n * n)), n
    assert [5 * 5, 235 * 235, 72335 * 72335] == [25, 55225, 5232352225]
    print("published solutions 5, 235, 72335 verified (n and n^2 all prime digits)")

    cur = ['']
    sols = []
    T = []
    for k in range(1, L + 1):
        nxt = []
        mod = 10 ** k
        for suf in cur:
            for d in '2357':
                s = d + suf
                v = int(s)
                if allprime(str((v * v) % mod).zfill(k)):   # tail of n^2 all prime
                    nxt.append(s)
                    if allprime(str(v * v)):                 # full n^2 all prime
                        sols.append(v)
        cur = nxt
        T.append(len(cur))

    sols = sorted(set(sols))
    print("COMPLETE search over all n with <= %d digits -> solutions:" % L, sols)
    assert sols == [5, 235, 72335], "unexpected solution set!"

    alpha = T[-1] ** (1.0 / len(T))
    exp_tail = sum(T[d - 1] * 0.4 ** (d - 1) for d in range(6, L + 1))
    print("valid-suffix growth alpha ~ %.4f  (T_%d = %d)" % (alpha, L, T[-1]))
    print("expected #solutions beyond d=5 (heuristic) ~ %.3f  -> only these three"
          % exp_tail)
    print("OK: exactly 5, 235, 72335 up to %d digits; heuristic says no more." % L)


if __name__ == "__main__":
    main()
