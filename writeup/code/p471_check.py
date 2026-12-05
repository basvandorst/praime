"""Puzzle 471 validation.

Q1 (Seidov): are 5, 235, 72335 the only n such that n AND n^2 use only the prime
digits {2,3,5,7}?   {5,235,72335}^2 = {25, 55225, 5232352225}.

Method.  Every digit of n must be in {2,3,5,7}, and the low k digits of n^2 depend
only on n mod 10^k.  So we grow candidate n from the right: a length-k "valid
suffix" is a string over {2,3,5,7} whose square's last k digits are all in
{2,3,5,7}.  Every solution of length d is a valid suffix of length d, so
enumerating all valid suffixes up to length L and testing the FULL square is a
COMPLETE search over all n with at most L digits.

Proved structure facts checked here:
  (1) every solution ends in 5 (only 5^2=25 ends in a prime digit);
  (2) 0/4 branching: prepending any prime digit a to a valid suffix s (x=int(s))
      gives y=a*10^k+x with y^2 == x^2 (mod 10^{k+1}) -- because x ends in 5, so
      2*a*x == 0 (mod 10).  Hence all four extensions expose the SAME digit
      (digit k of x^2) and are valid together or not at all; a node is fertile
      (has 4 children) iff digit k of x^2 is in {2,3,5,7};
  (3) the tree is infinite: n_k = 3...35 (k threes) = (10^{k+1}+5)/3 satisfies
      n_k^2 = 1...1 2...2 5 (k ones, k+1 twos, a 5), so its low k+2 digits are all
      prime -> valid suffix for every k; equivalently x=5/3 in Z_10 has digits
      ...33335 and x^2=25/9 has digits ...22225, all in {2,3,5,7}.

Result.
  * Complete to L digits: the only solutions are 5, 235, 72335.
  * Valid-suffix count T_d ~ alpha^d, alpha ~ 1.646.  The ~(d-1) leading digits of
    n^2 are uncontrolled, each prime with prob 0.4, so expected d-digit solutions
    ~ T_d * 0.4^(d-1) ~ 0.66^d: convergent, ~0.49 beyond d=5.  Unconditional
    finiteness is open (control of the leading digits of a square); conditional on
    leading-digit equidistribution, almost certainly 5, 235, 72335 are the only ones.

    (ulimit -v 3000000; python3 p471_check.py 22)     # L = max digits (default 22)
"""
import sys
import itertools

PD = set('2357')


def allprime(s):
    return all(c in PD for c in s)


def valid_suffix(s):
    """low len(s) digits of int(s)^2 all in {2,3,5,7}."""
    k = len(s)
    x = int(s)
    return allprime(str((x * x) % 10 ** k).zfill(k))


def check_last_digit():
    """(1) only n ending in 5 can have n^2 end in a prime digit."""
    good = [d for d in '0123456789' if str((int(d) ** 2) % 10) in PD]
    assert good == ['5'], good
    assert str(5 * 5 % 100) == '25'
    print("fact 1 OK: every solution ends in 5 (n^2 ends in 25)")


def check_branching(depth=7):
    """(2) y^2 == x^2 mod 10^{k+1}; nodes have 0 or 4 children; fertile <=> digit_k(x^2) in P."""
    agree_bad = frag_bad = 0
    hist = {}
    checked = 0
    for k in range(1, depth + 1):
        for t in itertools.product('2357', repeat=k):
            s = ''.join(t)
            if not valid_suffix(s):
                continue
            checked += 1
            x = int(s)
            for a in '2357':
                y = int(a + s)
                if (y * y - x * x) % 10 ** (k + 1) != 0:
                    agree_bad += 1
            nch = sum(1 for a in '2357' if valid_suffix(a + s))
            hist[nch] = hist.get(nch, 0) + 1
            dk = (x * x // 10 ** k) % 10
            if nch not in (0, 4):
                frag_bad += 1
            if (nch == 4) != (str(dk) in PD):
                frag_bad += 1
    assert agree_bad == 0 and frag_bad == 0, (agree_bad, frag_bad)
    assert set(hist) <= {0, 4}, hist
    print("fact 2 OK: %d valid suffixes to depth %d; y^2==x^2 mod 10^(k+1); "
          "children in {0,4}; fertile <=> digit_k(x^2) in P" % (checked, depth))


def check_infinite_family(kmax=200):
    """(3) n_k = 3^k 5 = (10^{k+1}+5)/3, n_k^2 = 1^k 2^(k+1) 5; 10-adic solution 5/3."""
    for k in range(1, kmax + 1):
        n = (10 ** (k + 1) + 5) // 3
        assert str(n) == '3' * k + '5', (k, n)
        assert str(n * n) == '1' * k + '2' * (k + 1) + '5', k
        # n_k is a valid suffix of length k+1 (its own length):
        assert valid_suffix(str(n))
    # 10-adic: n_k = 5/3 mod 10^{k+1}; (n_k)^2 = 25/9 mod 10^{k+1}; both digit-sets in P
    for k in (5, 20, 60):
        m = 10 ** (k + 1)
        n = (10 ** (k + 1) + 5) // 3
        assert 3 * n % m == 5 % m
        assert (n * n) % m == 25 * pow(9, -1, m) % m
        assert allprime(str(n * n % m).zfill(k + 1))
    print("fact 3 OK: n_k=3^k5, n_k^2=1^k 2^(k+1) 5 for k<=%d; 10-adic solution "
          "x=5/3=...33335, x^2=25/9=...22225 (all digits in {2,3,5,7})" % kmax)


def main():
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 22

    # the three published solutions
    for n in (5, 235, 72335):
        assert allprime(str(n)) and allprime(str(n * n)), n
    assert [5 * 5, 235 * 235, 72335 * 72335] == [25, 55225, 5232352225]
    print("published solutions 5, 235, 72335 verified (n and n^2 all prime digits)")

    check_last_digit()
    check_branching()
    check_infinite_family()
    print("branching lemma OK (y^2 == x^2 mod 10^(k+1); nodes have 0 or 4 children; "
          "fertile <=> digit_k(x^2) in P)")
    print("infinite family OK: n_k = 3^k 5, n_k^2 = 1^k 2^(k+1) 5; "
          "10-adic solution x = 5/3 = ...33335")

    # COMPLETE search by the 0/4-branching suffix tree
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
