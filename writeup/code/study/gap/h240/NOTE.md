# h240 - idea 14, the extremal problem for the K_0 wall

Registered 09:44 UTC 27 Dec 2026 (PREDICTION.txt, sha256 in REGISTERED.sha256), run 09:45-10:05 UTC.

## What idea 14 asks

Section 234 located the wall: the coefficient of e(hY/x) in the tilted part is Phi_h({Y/x^2}) with
Phi_h(b) = (e(-h delta(b)) - 1)/(2 pi i h) and delta(b) = min_{k <= 3K_0}(k^2 gamma + ||k b||);
|Phi_h| <= 1.43/K_0 pointwise, but ||hat Phi_h||_1 = 0.28-0.33, so the triangle inequality over R
loses a factor 0.2 K_0. Idea 14 asks whether that factor is forced, by posing the Beurling-Selberg
problem with an l^1 constraint on the transform: minimise sum_R |hat Phi(R)| over weights that
majorise the cell indicator.

## 1. The constants, recomputed independently (wall.py, wall.json)

FFT on 2^22 points, kmax = 3K_0, two scales. max delta * K_0 = 1.4282 (gamma=1e-4), 1.4400 (1e-6);
mean delta * K_0 = 0.79251, 0.79277. ||hat Phi_1||_1 = 0.32878 (1e-4), 0.27654 (1e-6) - section 234's
0.329 and 0.277 reproduced to three digits by my own code. ||hat delta||_1 = 0.32835, 0.27649: the
same to four digits, so the wall is a statement about delta alone and I work with delta below.
Wall ratio ||hat Phi_1||_1 / ||Phi_1||_inf = 5.709 = 0.2315 K_0 and 21.989 = 0.1921 K_0 - 234's
"0.2 K_0", confirmed.

## 2. The killer, derived before any LP: the majorant problem is degenerate, and its floor is worse

For any G >= 1_W with G >= 0, G is the sum of its Fourier series, so
    ||hat G||_1 >= ||G||_inf >= 1,
with equality attained by G == 1. Three consequences, all exact:

(a) The stated extremal problem has optimum exactly 1, attained by the constant function. The
    constant carries no cancellation at all, so the optimum of the functional as posed is the
    trivial bound. The problem has no tension in it until the main term is also constrained
    (hat G(0) <= (1+eps) delta), and that constraint does not lower the floor.
(b) Measured against the main-term scale delta, every majorant pays ||hat G||_1/delta >= 1/delta
    = 1.2618 K_0 (gamma=1e-4), 1.2614 K_0 (1e-6) - computed from the measured mean delta.
(c) So a majorant is strictly WORSE than the weight we already have: 1 against 0.277, a factor 3.6,
    and the reason is structural. Phi_h is small pointwise (1.43/K_0) and rough; a majorant must
    reach 1 to cover the indicator and so throws the smallness of the amplitude away. Majorising is
    the wrong move for an amplitude that is already o(1).

## 3. The threshold: what ratio would 48 need (thresh.py)

Trivial per harmonic X/K_0 = 0.8736 Y^(1/3) (234's 0.88). Budget eps Y^(1/3) over h <= K_0 harmonics,
so eps Y^(1/3)/K_0 per harmonic. Granting PERFECT square-root cancellation in every inner sum,
|sum_x e(hY/x + R Y/x^2)| = X^(1/2) = Y^(1/4), the route closes iff
    ||hat G||_1 * Y^(1/4) <= eps Y^(1/3)/K_0 = 0.8736 eps Y^(1/6),  i.e.  ||hat G||_1 <= 0.8736 eps Y^(-1/12).
Achieved 0.277. Deficit exactly Y^(1/12): factor 3.17 at Y = 1e12, 31.7 at 1e24, 3171 at 1e48.
This is the second, independent kill: idea 14 optimises a constant where a POWER is missing. No
choice of weight that is bounded in K_0 can close a Y^(1/12) gap, and the floor of (2) says the
best majorant is 3.6 times worse than the status quo rather than better.

## 4. The non-degenerate variant, priced by LP (lp.py, lp2.py, lp3.py, lp3.json)

The honest version of idea 14 is approximation, not majorisation: minimise ||hat G||_1 over G with
||G - delta||_inf <= eta. The budget fixes eta: error eta X per harmonic, over K_0 harmonics, must
stay under eps Y^(1/3), so eta <= 0.874 eps Y^(-1/3), and delta/K_0 = 0.79/K_0^2 = 0.60 Y^(-1/3) is
the same order. So eta = delta_max/K_0 is the budget-forced precision, and the question is whether
the 0.3 survives at it.

LP in the cosine basis (delta is even), variables c_R for R <= Rmax, objective |c_0| + 2 sum|c_R|,
constraints |G(x_i) - delta(x_i)| <= eta on a half-period grid, HiGHS:

| gamma | K_0 | Rmax | LP optimum | ||hat delta||_1 | ratio | optimum/mean delta |
|---|---|---|---|---|---|---|
| 3e-3 | 7.937 | 180 | 0.27358 | 0.42392 | 0.645 | 0.345 K_0 |
| 1e-3 | 11.447 | 260 | 0.26209 | 0.37371 | 0.701 | 0.331 K_0 |

Optimality is certified, not asserted: the weak-duality bound -b'lambda recomputed from scratch
equals the primal optimum to 14 digits at both scales (0.27357926334045635 vs ...646;
0.26208609054792315 vs ...453), with dual feasibility max_R(|y'A|_R - w_R) = 1.2e-14 and 3.3e-14.
The grid LP is a relaxation of the continuum problem, so its value is a true LOWER bound; at
gamma=1e-3 a solution computed at 0.85 eta verified feasible on a 16x finer grid (sup violation
0.010453 <= eta = 0.010929) gives the upper side, so the continuum optimum is sandwiched in
[0.26209, 0.27556].

Reading: the LP shaves 30-36 % off the Wiener norm and nothing more. In the wall normalisation the
OPTIMAL weight still costs 0.33-0.35 K_0 against Phi_h's own 0.35-0.41 K_0 - the same constant, the
same K_0. The shave also shrinks as K_0 grows (0.645 -> 0.701), i.e. the trend runs against the idea.

Control (P5): at the useless precision eta = delta_max the LP optimum is exactly 0.0 (G == 0 is
within delta_max of delta). So it is the roughness scale, not the sup norm, that forces the mass -
which is what 234 said in words and this prices.

## 5. Verdict

Idea 14 is DISPROVED, twice over and for different reasons. The problem as stated is degenerate (its
optimum is the constant function) and its floor 1/delta = 1.26 K_0 is 3.6 times worse than the weight
we already use; the non-degenerate approximation variant is solvable and its certified optimum is
0.33-0.35 K_0, the same wall with a 30 % better constant. Meanwhile the requirement is Y^(-1/12)
even granting perfect square-root cancellation, so a constant was never the thing in deficit.
The K_0 wall is not an artefact of the majorant. It is the Wiener norm of the Farey min-function
delta, and that is a property of the cell geometry, not of our choice of weight.

## Failed and altered clauses

1. P4's held-out clause asked for a second, LARGER K_0 (gamma=1e-4, K_0=24.66). It did not run:
   HiGHS exhausted memory at the Rmax that scale needs (460 and 1400 both died with bad_alloc under
   a 3.4 GB cap), and at Rmax=300, which does fit, 19 % of the target's Wiener mass lies above the
   truncation, so the comparison would have been unfair. I substituted a SMALLER scale, gamma=3e-3.
   This is a failed clause, reported as such. It does not flatter the verdict: across the two scales
   I do have, the shave shrinks as K_0 grows.
2. My first dual certificate was negative (-0.4374) from a sign-convention error in lp2.py - I wrote
   y'd - eta|y| where min c'z subject to Az <= b gives -b'lambda. Corrected in lp3.py, where the
   certificate matches the primal to 14 digits. My error, not the solver's.
3. P5's automatic feasible-on-fine-grid flag read false at both scales, because the 16x grid finds a
   slightly larger delta_max (0.12510 vs 0.12475) than the coarse one. Cosmetic; the predicted
   optimum 0.0 was exact.
4. The first lp.py run at gamma=1e-3 returned a solution whose true sup violation (0.012063) exceeded
   eta (0.010898) by 10.7 %: the coarse grid let the constraint slip between points. Since a
   relaxation only lowers the optimum, the inequality direction of P4 was never at risk, but the
   upper side of the sandwich had to be recomputed at 0.85 eta and verified. Recorded because the
   first number was quoted before I had checked it.

Not re-derived here, taken from the log: K_0 = 1.1447 Y^(1/6); c' ln2 = 0.4800343; the
coefficient-blind moment cap s <= 3/2 (250); what 48 owes (276); ideas 8 and 9 (277, 278).
Literature named from recall only, references/ holding neither: Beurling, Selberg, Vaaler,
Graham-Vaaler, Carneiro-Littmann on extremal majorants; Wiener on the algebra A(T).
