# h250 — idea 26: hardness equivalences for the near-divisor problem

Fork of 27 Dec 2026, 12:12–12:2x UTC. Registered `PREDICTION.txt` (sha256 in
`REGISTERED.sha256`) at 12:15:23 UTC, before any run; `VERDICT_BEFORE_HELDOUT.txt`
hashed at 12:17:51 UTC, before the held-out 1e13 run.

## Task

Idea 26 asks for a reduction theorem: locating all x <= sqrt(Y) with ||Y/x|| < 1/M is
(a) equivalent to factoring Y for M >= sqrt(Y), and (b) for smaller M equivalent to
finding the band divisors of all integers within sqrt(Y)/M of Y. Deliver it with both
directions, or show it false.

## What was found

1. **(a) is true, as an exact set identity, and that is the problem.** Theorem ND1: for
   M >= A = floor(sqrt Y), ND(Y,M) = {x <= A : x | Y}. One line: x <= A <= M makes the
   tolerance x/M <= 1, and an integer min(r, x-r) below 1 is zero. Tested 210 random
   (Y, M=A) at 1e8/1e10/1e12 against sympy `divisors`: 0 failures. The divisor list below
   sqrt(Y) determines the factorisation (at most one prime factor exceeds sqrt Y), so both
   directions hold up to d(Y)*polylog = Y^o(1). It is not a reduction between two different
   problems; it is the same problem written twice.

   Refinement, also exact (600/600): the collapse is *partial at every M* —
   ND(Y,M) restricted to x <= M is exactly the divisors of Y up to M. This is where the
   O(ln M) term in the size law comes from.

2. **It is toothless at every power.** Induced factoring exponent is c, with no loss. But
   factoring is subexponential (NFS L[1/3], *recall*), so "at least as hard as factoring"
   gives no power lower bound at all: it bites only against polylog, i.e. only point 50.
   Idea 26 concedes this ("subexponential, fine for 49") but then treats the equivalence as
   pinning something; it does not. The honest reading is the reverse: ND(Y, M >= A) is
   solvable subexponentially, *faster than its own trivial sqrt(Y)-division baseline*
   (section 288's one-division-per-column test). A hardness claim whose contrapositive
   beats the naive algorithm is not a barrier.

3. **(b) is false as stated.** Theorem ND2 (0 failures of 104400 exact-integer triples):
   x is a near-divisor iff x | N for some N with |N - Y| < **x/M**. The shell is tapered,
   not rectangular. Idea 26's version is an inclusion; equality of shape holds only at the
   top x ~ sqrt(Y), which is where Theorem N works, which is why the error never showed.
   Expected sizes derived before measuring: |ND| = 2A/M + O(ln M) and
   |Rect(A/M)| = (2A/M)(1 + ln(M/2)); measured to 1 % at 1e12 across M = 10..1000, so the
   rectangular picture **overcounts by exactly 1 + ln(M/2)**.

4. **The statement with teeth is not a hardness equivalence at all** but the balance the
   size law forces (Theorem ND3): with >= 1 unit per harmonic and >= 1 per unresolved
   point, cost >= min_M[M + 2 sqrt(Y)/M] = 2 sqrt(2) Y^(1/4) at M* = sqrt(2) Y^(1/4).
   Measured 1.024x at three scales, held out 1.0116x at 1e13, M* within 0-3 %. This is
   unconditional, is the global analogue of section 288's per-piece 2 sqrt(2 l), and blocks
   polylog for every approximate-and-round method while leaving 49 untouched (1/4 < 1/3).

5. **Self-similarity, proved with its constant**: M * H = sqrt(Y) exactly, fixed point H = 1
   at M = sqrt(Y); resolving a window of length h needs M >= sqrt(Y)/h. The shell's size
   matches Theorem W: measured/(2H+1)ln(A/z) = 0.967, 0.995, 0.997. This is the proof that
   PAPER_BARRIER_27DEC.md section 6 explicitly carries as heuristic, with two corrections
   (tapered, exact constant).

## Clauses

None failed. C1 210/210; C2 104400 triples, 0 failures; C3 0.992-1.061 (bar [0.90,1.10]);
C4 0.893-1.005 (bar [0.85,1.15]); C5 1.0238/1.0231/1.0239 and M* 1.034/0.999/1.000;
C6 held out at 1e13: 0.9993-1.0333 and 1.0116/1.000; C7 0.967/0.995/0.997.

Two process notes against myself: the first C2 run used 43200 triples against the
registered >= 1e5 and was rerun at the registered size before reporting; and the 1.02 in
item 4 is the discrete M-grid, not an excess over 2 sqrt 2, so the floor is quoted as
2 sqrt 2 Y^(1/4) and not as 2.9 Y^(1/4).

**Owed.** ND3 charges one unit per unresolved point. A method that repairs the exceptions
in bulk is not covered and nothing here excludes one — that is the assumption to break, and
it is the same escape hatch as section 286 Prop 3's.

## Files

`nd.py` (ND/Rect sets, T1, T2, sizes, balance), `band.py` (C7 by the dual sum, exact),
`sizes.json`, `bal.json`, `band.json`, `heldout.json`, `PREDICTION.txt`,
`VERDICT_BEFORE_HELDOUT.txt`, `REGISTERED.sha256`.
