"""Cost law with multiplicities (RESEARCH.md section 4, PROOF_512.md).

N(x) = #{(n_{k,i})_{k, i <= m_k} : prod n_{k,i}^k <= x} for a multiplicity dict {k: m_k}, by slices:
  - the unit coordinates (k = 1) form the inner block: one -> floor, two -> D(Y) by the hull walk,
    three -> D_3(Y) by the minimum-coordinate formula below;
  - with one unit coordinate the inner block is C2(Y, 1, k2) of nk.py (hull on a^1 b^k2 <= Y);
  - every other coordinate is enumerated (nested loops over n with n^k <= remaining).
Operation count = Stat.ops of hull.py (direct columns + hull steps) plus one per enumerated tuple.

D_3 by the minimum m of the ordered triple (m <= Y^{1/3}):
  D_3(Y) = sum_m [ 3 (D(Y/m) - 2 S_hyp(Y/m, m) + m^2) + 3 (floor(Y/m^2) - m) + 1 ],
the three terms being: exactly one coordinate equal to m (3 positions, the other two > m, counted
by inclusion-exclusion on the hyperbola b c <= Y/m), exactly two equal to m, all three equal.
Cost: sum_m (Y/m)^{1/3} log = Y^{5/9} log Y (the slice bound of RESEARCH.md).

Naive slicing is the wrong tool when two unit coordinates sit next to square coordinates: the squares
are enumerated up to x^{1/2}, which costs x^{1/2} however cheap each slice is; gcount.G swaps the roles
for large squares and gets 5/12 (pi mod 2).  Those cases are listed with a small range to show the 1/2.

check: validates against the representation table of theorem_a_modm.py for x <= 10^5.
cost:  ops at x = 10^8, 10^10, ... and local slopes log(ops ratio) / log(100)."""
import sys, time, math
from nk import C2, iroot, Stat
from gcount import D, S_hyp

def D3(Y):
    tot = 0; m = 1
    while m ** 3 <= Y:
        Ym = Y // m
        tot += 3 * (D(Ym) - 2 * S_hyp(Ym, m) + m * m) + 3 * (Y // (m * m) - m) + 1
        m += 1
    return tot

def N_mult(x, mult):
    coords = sorted(k for k, c in mult.items() for _ in range(c) if 2 ** k <= x)
    if not coords: return 1
    units = coords.count(1)
    if units >= 2:
        if units > 3: raise ValueError("at most three unit coordinates")
        inner = D if units == 2 else D3
        rest = coords[units:]
    elif len(coords) == 1:
        return iroot(x, coords[0])
    else:
        k1, k2 = coords[0], coords[1]
        inner = (lambda Y: D(iroot(Y, k1))) if k1 == k2 else (lambda Y: C2(Y, k1, k2))
        rest = coords[2:]
    total = 0
    def rec(i, rem):
        nonlocal total
        if i == len(rest):
            Stat.ops += 1
            total += inner(rem) if rem >= 1 else 0; return
        k = rest[i]; n = 1
        while n ** k <= rem:
            rec(i + 1, rem // n ** k); n += 1
    rec(0, x)
    return total

CASES = [  # name, multiplicities, predicted exponent (heuristic, RESEARCH.md / PROOF_512.md), largest 10^e
    ("D_2 {1:2}",                   {1: 2},                 "1/3 (+log)",  16),
    ("D_3 {1:3}",                   {1: 3},                 "5/9 (+log)",  14),
    ("mu mod 3 {1:2,3:2}",          {1: 2, 3: 2},           "1/3 (+log^2)", 16),
    ("D_3 and a cube {1:3,3:1}",    {1: 3, 3: 1},           "5/9",         14),
    ("sqfree {1:1,2:1,4:1,8:1}",    {1: 1, 2: 1, 4: 1, 8: 1}, "1/4 (+log)", 16),
    ("{1:1,3:1,9:1}",               {1: 1, 3: 1, 9: 1},     "1/5",         16),
    ("pi mod 2 naive {1:2,2:1,4:1,8:1}", {1: 2, 2: 1, 4: 1, 8: 1}, "1/2 naive; 5/12 with the swap (gcount.G)", 12),
    ("mu mod 4 naive {1:3,2:2,4:2}", {1: 3, 2: 2, 4: 2},   ">= 5/9; the naive sum converges to 5/9 with constant zeta(10/9)^2 ~ 92 (M4.md)", 10),
]

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "check":
        from theorem_a_modm import rep_table
        import random
        rng = random.Random(5)
        bad = 0; n = 0
        for name, mult, _, _ in CASES:
            lim = 10 ** 5
            rep = rep_table(mult, lim)
            pref = [0] * (lim + 1)
            for i in range(1, lim + 1): pref[i] = pref[i - 1] + rep[i]
            xs = list(range(1, 300)) + [rng.randint(300, lim) for _ in range(40)] + [lim]
            fails = sum(1 for x in xs if N_mult(x, mult) != pref[x])
            bad += fails; n += len(xs)
            print(f"{name:36s} failures {fails}/{len(xs)}", flush=True)
        print("total failures", bad, "of", n)
    else:
        for name, mult, theta, emax in CASES:
            prev = None; parts = []
            for e in range(8, emax + 1, 2):
                x = 10 ** e; Stat.ops = 0; t = time.time()
                N_mult(x, mult); ops = Stat.ops; dt = time.time() - t
                slope = "" if prev is None else f" slope {math.log10(ops / prev) / 2:.3f}"
                parts.append(f"10^{e}: {ops:,} ({dt:.0f}s){slope}")
                prev = ops
                if dt > 300: break
            print(f"{name:36s} predicted {theta} | " + " | ".join(parts), flush=True)
