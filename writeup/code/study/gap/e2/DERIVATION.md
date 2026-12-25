# Lower bounds for a window count from linear spectral data (rung E dual, loops 214-216, fork gapE2)

Plain-text math. Labels: proved / classical / derived / heuristic / computed.

## 0. The two models

Model A (F_q[t], exact). G_m = group of classes (order N = q^m, m = n - k); a window of size h = q^k is one class c.
F : G_m -> Z>=0, F(c) = Psi_n(c) = sum of Lambda over prime powers of degree n in the class. The algorithm may read
hat F(chi) = sum_c F(c) chi(c) for characters chi of its choice (adaptively) and must output F(c0).
(Reading hat F(chi) is reading the n-th power sum of the zeros of L(u, chi).)

Model B (cyclic / Z). mu = a non-negative measure on a range of L consecutive integers (the primes, weight 1 or
Lambda), the range read as the cyclic group Z/L or as points n/L on the circle. The algorithm reads Fourier
coefficients hat mu(j) = sum_n mu(n) e(-jn/L), |j| <= J ("zeros up to height T" with J/L = T/(2 pi x): a test
function with transform supported in [-T, T] sees n near x at frequencies up to T/(2 pi x) cycles per integer).

In both models the algorithm's only other knowledge is the PRIOR, a set of admissible F. A lower bound = two
admissible F agreeing on the data and differing at the target.

## 1. No prior: all coefficients (proved, trivial)

If every real F is admissible, F(c0) = N^-1 sum_chi hat F(chi) conj(chi(c0)) and every coefficient has weight of
modulus 1/N: omit one chi (and its conjugate) and F + t Re(chi) agrees on the data and moves F(c0) by t Re chi(c0).
So N coefficients = x/h, the time-bandwidth count, is exact in the prior-free model. Coarser windows (ii) are the
characters of quotients: part of the data, no constraint. The Weil bound (iii) restricts t to |t| <= const q^(n/2):
it bounds the error by a number far above 1 until all but O(h^2 n^2 / (m^2 q^n)) ... of the coefficients are read
(each unread coefficient can move F(c0) by 2 (m-1) q^(n/2) / N = 2 (m-1) h q^(-n/2); positive integer certainty
needs the sum over unread ones below n/2). So with Weil alone the unread set U must satisfy
|U| < n q^(n/2) / (4 (m-1) h): the square-root barrier appears here: for h > q^(n/2) n/(4m) even ZERO coefficients
suffice to bound the error below... no: the bound says: Weil alone certifies the count when
|U| (m-1) h q^(-n/2) * 2 < n/2. With U = everything (N = q^n/h): 2 (m-1) q^(n/2) < n/2 never. With |U| small it
is a real saving only of q^(n/2)/h coefficients: negligible for h below q^(n/2). (derived)

## 2. Positivity prior: the dual certificate (proved) and the count of atoms

Let F >= 0 with atoms A = {c : F(c) > 0}, P = |A|, and let Q be the set of characters read (conjugation-closed,
real dimension |Q|). By LP duality, max{G(c0) : G >= 0, hat G = hat F on Q} = F(c0) = 0 for an empty class c0
if and only if there is a real p in span(Q) with

    p >= 0 on G_m,  p = 0 on A,  p(c0) > 0.                                   (*)

(If p exists: 0 = <p, F> = <p, G> >= p(c0) G(c0). Conversely LP duality gives p with <p, F> = 0.)  (proved)

Consequences.
(a) (proved) Necessary: the evaluation at c0 is not in the span of the evaluations at A, as functionals on
    span(Q). For Q in general position this needs |Q| >= P + 1. So a generic (e.g. random) set of fewer than
    P + 1 = rho N + 1 coefficients certifies no empty class: the threshold fraction f* >= rho, rho = P/N.
    For small windows rho ~ h/n, so f* N >~ (x/h)(h/n) = x/n = the number of primes of degree n: the number of
    coefficients needed is at least the number of primes in the WHOLE range, whatever the window. (derived; generic)
(b) (classical, circle case of Model B: Caratheodory-Fejer / Toeplitz) for mu >= 0 on the circle with P atoms and
    low-pass data |j| <= J: a non-negative trigonometric polynomial of degree J vanishing at P points has a double
    zero at each, so J >= P; and J = P suffices (p = prod |e(theta) - e(theta_i)|^2). Exact statement:
    THEOREM B. In the model "mu is a non-negative measure on the circle, data = Fourier coefficients |j| <= J",
    certifying mu({c}) = 0 at a point outside the support is possible iff J >= P = number of atoms. (proved)
    In the units of the zeros: the range (x, 2x] holds P = x/ln x primes and J/L = T/(2 pi x) with L = x gives
        T >= 2 pi x / ln x.
    Localising first does not help: restricting to a sub-range of length L' by a smooth cutoff needs the
    frequencies up to the same density J/L' = (primes per integer): T >= 2 pi x / ln x again. (derived)
(c) Integrality of the support (the atoms sit on integers) replaces "p >= 0 on the circle" by "p >= 0 on the
    grid": double zeros are no longer forced, and the proved bound weakens to the dimension count J >= P/2
    (2J + 1 real parameters, P conditions), i.e. T >= pi x / ln x. COMPUTED (cyc.py, windows of 128 integers at
    1e6, 1e6 + 1000, 1e9, LP with exact data): the threshold is J* = P exactly (8, 12, 9): the circle bound holds
    on the grid. With the sieve prior (support on z-rough integers, z = 2, 3, 7) J* = P - 1, P - 2, P - 2..3.
    Above the Nyquist rate J = L/2 (T = pi x) the data is everything. Section 5 of GAP_25DEC measured 1.5 x for a
    Gaussian kernel with rounding (a stable LINEAR read-out); the LP read-out (non-linear, exact data) needs
    T = 2 pi x / ln x: a saving of the factor (ln x)/2..(ln x)/4, never a power of x.
(d) Stability (classical: super-resolution, Donoho; Candes-Fernandez-Granda): recovery below the Nyquist rate
    from positivity is stable only when the atoms are separated by more than about 1/J; the primes have gaps
    of 2, so a stable certificate needs J/L ~ 1/2 after all: T ~ pi x. The saving factor ln x of (b), (c)
    exists only with data of precision exponentially small in the number of unresolved atoms. (classical; heuristic
    in the application)

## 3. What the experiment measures

Random Q, LP with F >= 0 (+ Weil box), 6 targets per trial: the threshold fraction f* against rho. Prediction
registered in PREDICTION.txt: rho - 0.05 <= f* <= min(1, 3.5 rho). Results: RESULT.md.

## 4. The multiplicative prior (iv): where the model stops being a lower bound

The data per character is not one number: L(u, chi) has degree <= m - 1, so m - 1 zeros give hat Psi_d(chi)
for ALL degrees d. And the characters are tied together by the Euler product: for d < m the class function
Psi_d is known without any zero (monics of degree d < m fill distinct classes: A_d is explicit), hence
hat Psi_d(chi) = - sum of d-th powers of the zeros is KNOWN for d = 1..m-1 for every chi: that is m - 1
equations for m - 1 zeros: all L-polynomials are determined by the classes of the polynomials of degree < m.
This is the recursion n A_n = sum Psi_j * A_(n-j) of section 9 (GAP_25DEC): it uses NO oracle at all. So in
F_q[t] the query model is beaten trivially in "queries" (zero queries) and the cost is the convolution, q^m per
character-free step: the bound that matters is computational, not informational. (proved)
Every lower bound above therefore says only: a method that treats the spectral data as independent numbers
and reads the window LINEARLY (plus positivity) needs about (number of primes in the range) of them.
The door for rung E: non-linear relations between different characters / zeros that come from the Euler
product at small degree (small primes), i.e. compute the needed band of the spectrum from the small primes
instead of reading it: over Z this is the approximate functional equation / Riemann-Siegel (the zeros' sum
over a band from n <= sqrt(T) terms) and it is what gives Lagarias-Odlyzko x^(1/2). Going below needs a
relation that produces the window's high-frequency content from fewer than sqrt terms.
