# h290 — the adversary section 333 named, and what it turned out to be (section 334)

Registration: `PREDICTION_ADDENDUM.txt` (the addendum of h289's file, hashed before the run as
`REGISTERED_ADDENDUM.sha256` in `../h289/`). Clauses A1, A2, A3.

## Outcome of the three registered clauses

- **A1 FAILED.** Max rho = |S|M/(2l) over 550 *sampled* pieces is **1.475**, below the 1.86 of
  the 75 tiled pieces and below my registered band [1.9, 3.5]. But the quantity A1 was about is
  **unbounded** — see below. The clause failed because sampling hides the one piece that matters.
- **A2 held, for the wrong reason.** 0 of 550 pieces have |E'| >= 1/2 (band [0 %, 1.5 %]); I
  wrote that I expected it non-zero. It is non-zero, at a piece sampling never draws.
- **A3 FAILED.** I predicted divisor-aligned x0 would not inflate rho or |E'|. On highly
  composite Y (963761198400, 6720 divisors; 735134400) with 60 aligned pieces each, max rho is
  **1.197 and 1.272** — *tamer* than random pieces. Divisor alignment is not the adversary. The
  2.083 I had attributed to alignment at Y = 10^12 came from the six aligned pieces including
  x0 = 10^6 = floor(sqrt Y), i.e. the first piece of the band.

## What the adversary actually is

Not divisor alignment, and not Y being a perfect square (`sqpiece.py`: the non-square controls
Y = 10^12+1 and 999999999989 give the same rho). It is **the first piece of the band**,
x0 = floor(sqrt Y), whenever c = Y - x0^2 is o(x0).

**Mechanism (`mech.py`).** With Y = x0^2 + c, reducing mod x0^3 kills x0^4 and x0^3 t, so

    r_t = x0^2 (t^2 + c)  -  c x0 t  +  c t^2   (mod x0^3),

whose leading term gives r_t/D ~ ((t^2 + c) mod x0)/x0. When c = o(x0), every t with
t^2 < x0/M satisfies t^2 mod x0 = t^2 < x0/M and so lies in S_- **automatically**. That is an
extra floor(sqrt(x0/M)) elements on top of the generic 2l/M. Measured automatic count against
sqrt(x0/M): 27/26.7, 61/60.9, 139/138.7, 317/316.2, 720/719.8, 1638/1637.4 — exact at six
scales; the automatic segment is 77-84 % of |S_-|.

**The law.** rho ~ 1 + sqrt(x0 M)/(2l), which at x0 = sqrt(Y), l = Y^(2/7), M = sqrt(l) is

    rho ~ 1 + Y^(1/28)/2    —  unbounded.

Measured rho at the first piece: 1.560, 1.856, 2.083, 2.365, 2.648, **3.037** at Y = 10^8 to
10^18; ratio to the law 0.794, 0.868, 0.890, 0.916, 0.925, 0.950, rising monotonically to 1
(the law is an upper bound because the automatic segment overlaps the generic count).

`cdrive.py` isolates the driver at fixed x0 = 10^6: rho = 2.083 for c/x0 <= 0.001, 1.696 at
0.01, 0.74-0.91 for c/x0 in [0.1, 0.6], and **back to 2.113 at c/x0 = 1.000 exactly** — the
inflation recurs wherever c/x0 is near an integer, the Farey structure of section 286 item 3.
`band.py` shows the same across the band: rho = 2.083 at x0 = sqrt(Y) falls to 0.930 at
x0 = 1.0005 sqrt(Y), and rises again at x0/sqrt(Y) = 2 (rho 1.352) and 3 (1.149).

## Two consequences

1. **Section 333 item 4's threshold is void on this family.** It assumed rho <= 1.86; rho is
   unbounded. And |E'| at the first piece is 0.3585, 0.3308, 0.4528, **0.5263, 0.6266, 0.7311**
   at 10^8 to 10^18 — so Proposition BR4's collapse does not merely come close to failing there,
   it **fails outright from Y = 10^14 up**.
2. **Section 316's mechanism (iii) is contradicted at that piece, in section 316's own cut and
   its own M = 4 sqrt(l)** (`runs.py`). It reports "essentially every element of S is isolated",
   median runs/|S| = 1.0000, **minimum 0.9756**. At the first piece: runs/|S| = 0.429, 0.464,
   0.455 at Y = 10^10, 10^12, 10^14, with longest run exactly floor(sqrt(x0/M)) = 24, 50, 108.
   One interval covers half of S there, so "bounded cover: dead" is false on that piece and
   section 316's batch cannot have included it.

## Lesson against me

The tiling run blew up (x0 runs to infinity at finite piece index, since dx/dn = x^(4/3)/Y^(1/3)),
so I switched to sampling x0 uniformly in the band — and that switch is exactly what hid the
effect, because the effect lives at one endpoint. A method change made to control cost moved the
measurement off the only place the statistic is extreme.
