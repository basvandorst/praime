"""Puzzle 730 validation.

A number is *powerful* if every exponent in its prime factorisation is >= 2.
A number is *Achilles* if it is powerful but not a perfect power.

Claim used by the write-up:
  - A trio of three consecutive Achilles numbers would be three consecutive
    POWERFUL numbers (Achilles numbers are powerful).
  - There is no run of three consecutive powerful numbers up to 10^12
    (so a fortiori no Achilles trio there).
  - The smallest consecutive Achilles PAIR is 5425069447, 5425069448
    (matching the puzzle page).

Run: python3 p730_check.py
"""
import sympy

N = 10**12


def powerful_up_to(N):
    """All powerful numbers <= N, as a sorted list. n powerful <=> n = x^2 * y^3."""
    pw = set()
    y = 1
    while y**3 <= N:
        x = 1
        while x * x * y**3 <= N:
            pw.add(x * x * y**3)
            x += 1
        y += 1
    return sorted(pw)


def main():
    pw = powerful_up_to(N)
    pset = set(pw)
    print("powerful numbers <= 1e12:", len(pw))

    triples = [n for n in pw if (n + 1) in pset and (n + 2) in pset]
    print("three consecutive powerful numbers <= 1e12:", triples)
    assert triples == [], "a run of 3 consecutive powerful numbers would refute the reduction's premise"

    pairs = [n for n in pw if (n + 1) in pset]
    print("consecutive powerful pairs <= 1e12:", len(pairs), "e.g.", pairs[:5])

    def is_perfect_power(n):
        return sympy.perfect_power(n) is not False

    def achilles(n):
        return (n in pset) and not is_perfect_power(n)

    ach_pairs = [n for n in pairs if achilles(n) and achilles(n + 1)]
    print("consecutive Achilles pairs <= 1e12:", ach_pairs)
    assert ach_pairs == [5425069447], "smallest consecutive Achilles pair should match the page"

    # No Achilles trio below 1e12 (immediate from no 3 consecutive powerful).
    ach_trip = [n for n in pw if achilles(n) and achilles(n + 1) and achilles(n + 2)]
    print("consecutive Achilles trios <= 1e12:", ach_trip)
    assert ach_trip == []
    print("OK: reduction verified; no Achilles trio <= 1e12.")


if __name__ == "__main__":
    main()
