# h265 — idea 42: a three-variable hyperbola method for D(Y) mod 4

Registered before any run: `PREDICTION.txt` (sha256 in `REGISTERED.sha256`),
verdict hashed before the held-out run: `VERDICT_BEFORE_HELDOUT.txt`.
Scripts: `ident.py`, `cost.py`, `collapse.py`, `distcost.py`, `parity.py`,
`heldout.py`, `s4fix.py`, `liouville.py`; json beside each.

## Verdict

**Disproved.** The idea's own killer ("the m = 1 term is the whole problem; the method
only redistributes") points the right way but understates the case twice: the identity
the idea writes down is false, and the decomposition does not redistribute — it *levels*
at Y^(1/2), and its overhead against the m = 1 term grows as the per-term primitive
improves. Score 47, unmoved.

## 1. The object, and the identity the idea states is false

From section 136 (read, not recalled): D(Y) = floor(sqrt Y) mod 2, so the locator's
object is D_half(Y) = sum_{a <= sqrt Y} floor(Y/a) = (D(Y) + floor(sqrt Y)^2)/2, i.e.
D(Y) mod 4. Write T(Y) = sum_{n<=Y} ceil(d(n)/2), A(Y) = #{(q,m) : q prime, q m^2 <= Y}.

*Representation lemma (proved, 0 failures for Y <= 20000).* n has a representation
n = q m^2 with q prime iff exactly one exponent of n is odd, and then the representation
is unique. Hence A(Y) = #{n <= Y : exactly one odd exponent}.

But the increment of T is odd iff d(n) = 2 mod 4 or (n square and d(n) = 1 mod 4), i.e.
iff exactly one exponent is **1 mod 4** (section 136's "prime times square"), or n is a
square with d(n) = 1 mod 4. The two sets differ, and badly:

> **T(Y) = A(Y) mod 2 fails for 10241 of the 20000 Y below 20000** — a fair coin.
> (D_half against A: 9889 of 20000.)

*Corrected identity (0 failures for Y <= 20000; held out: 0 failures on 200 random Y in
[10^6, 2*10^6]).* With s = floor(sqrt Y),

    D_half(Y) - T(Y) = s(s-1)/2                       (as integers)
    T(Y) = A(Y) + B(Y) + S4(Y)                        (mod 2)

where B(Y) = #{n <= Y : n = p^(4k+3) m^2, p prime, p ∤ m} and
S4(Y) = #{squares n <= Y with d(n) = 1 mod 4}.

### The repair sits exactly on the wall

S4 is not a harmless edge term. In one line, d(k^2) = prod (2a_i + 1) = 3^(#odd a_i)
= 3^(Omega(k)) = **lambda(k) mod 4** (Liouville), so

    S4(Y) = (s + L(s))/2,    L = Liouville summatory function,   s = floor(sqrt Y),

verified exactly at five Y up to 3*10^6 (**0 failures**), and d(k^2) = lambda(k) mod 4
verified for all k <= 1732 (**0 failures**). S4(Y) ~ sqrt(Y)/2 (measured ratios 0.490,
0.493, 0.4945, 0.4979). So the parity of D(Y) mod 4 needs the parity of L(sqrt Y), whose
best known cost is (sqrt Y)^(2/3) = **Y^(1/3)** — the very exponent the idea is trying to
get under. The other correction is cheap: B(Y) ≈ c Y^(1/3)/ln Y (79 at Y = 20000) and
needs pi only at Y^(1/3), i.e. Y^(2/9).

My own registered statement of this characterisation said "squarefree kernel", which is
wrong and the held-out run caught it (377 failures of 1414); the corrected form above has
0 of 1414. Reported as a failed clause.

## 2. Levelling: the whole m-range costs Y^(1/2) whatever the primitive

For a primitive of exponent theta for pi(x) mod 2, term m costs (Y/m^2)^theta and

    sum_{m <= sqrt Y} (Y/m^2)^theta  =  Theta(Y^(1/2)) for EVERY theta < 1/2,

with constant 1/(1 - 2theta) — the per-term quality cancels exactly against the range
length (sum m^(-2theta) ~ M^(1-2theta)/(1-2theta) at M = Y^(1/2), and theta + (1-2theta)/2
= 1/2 identically). At theta = 1/2 it is Y^(1/2) log Y; only for theta > 1/2 is it Y^theta.

P3's numeric form failed as registered (I predicted a measured exponent 0.50 +- 0.01 and
got 0.539/0.530 at theta = 1/3 for Y = 10^12/10^16). The residual is exactly the constant:
ln(1/(1-2theta))/ln Y = 0.03976 predicted against 0.03946 measured at theta = 1/3, and
0.02509 against 0.02506 at theta = 1/4. The asymptotic statement is confirmed; the clause
was badly registered.

## 3. The split, with both balance points, in exact rationals

Cap m at M = Y^u. Cost = Y^theta M^(1-2theta) + (Y/M^2)^phi, with phi the exponent of the
dual side (phi = 1 means "sieve the primes q <= Y/M^2"). Solving,

    u = (phi - theta)/(1 - 2theta + 2phi),      total exponent = phi/(1 - 2theta + 2phi).

| variant | exponent | theta = 0 | 1/4 | 1/3 | 2/5 | 1/2 |
|---|---|---|---|---|---|---|
| m = 1 term alone | theta | 0 | 1/4 | 1/3 | 2/5 | 1/2 |
| symmetric split (phi = theta) | **theta** | 0 | 1/4 | 1/3 | 2/5 | 1/2 |
| split, dual side sieved (phi = 1) | 1/(3 - 2theta) | 1/3 | 2/5 | 3/7 | 5/11 | 1/2 |
| distinct-argument variant (item 5) | (1 + theta)/3 | 1/3 | 5/12 | 4/9 | 7/15 | 1/2 |
| whole m-range, per term (item 2) | 1/2 | 1/2 | 1/2 | 1/2 | 1/2 | 1/2 |

Two readings of the idea, both answered:

- **Pure redistribution, proved as an identity.** At phi = theta the balanced total is
  exactly theta. The balance point exists, and the cost at it equals the input exponent —
  for every theta. That is the idea's killer, as an exponent identity rather than a slogan.
- **Sieved dual side.** 1/(3 - 2theta) > theta exactly when (2theta - 1)(theta - 1) < 0,
  i.e. **theta < 1/2**, with equality at theta = 1/2 and theta = 1 (sympy-factored).

So the decomposition is **neutral at the known exponent** (Polymath 4's theta = 1/2, the
only exponent we have) and **strictly harmful for any better primitive**: the overhead is
Y^(2/21) at theta = 1/3 and Y^(1/3) at theta = 0. The method cannot be the source of an
improvement, only a consumer of one — it needs a better pi(x) mod 2 to produce a better
total, which is what it was supposed to deliver.

## 4. No mod-2 structure across m, and one artefact that is not noise

At Y = 10^8 (7071 terms) and at 20 random Y in [0.9, 1.1]*10^8 (control against a Y = 10^k
artefact): bit mean 0.4927 (controls 0.4902-0.4945), no dyadic block of length >= 8
constant, and no congruence structure (means by m mod 2, 3, 4, 6 all 0.486-0.496). Held
out at Y = 10^10 over m >= 32: bit mean 0.4914. P7's structure half **failed**: the bits
autocorrelate at 0.911, 0.885, 0.868 (lags 1-3) with 315 runs against 3536 expected
(controls: ratio 0.084-0.096). That is not arithmetic — it is floor collapse, item 5.

## 5. The one real structure (not registered, found while testing P7)

Y//m^2 takes only

    3 * 2^(-2/3) * Y^(1/3) = 1.88988 * Y^(1/3)

distinct values, because the distinct regime (m <= (2Y)^(1/3), where consecutive values
differ by >= 1) and the collapsed regime (values <= Y^(1/3)/2^(2/3), all hit) meet exactly
there: 2^(1/3) + 2^(-2/3) = 3/2^(2/3). Measured distinct/Y^(1/3) = 1.8858, 1.8890, 1.8896,
1.8898 at Y = 10^8 ... 10^14 and **1.8896, 1.8898 at two random Y** (7*10^11+13,
3*10^13+1) — not a 10^k artefact. So the m-sum needs pi at ~1.89 Y^(1/3) points, not
sqrt Y; 0.8431 of them keep odd multiplicity at every scale, so there is no further mod-2
collapse. Both parts of this variant balance at (1 + theta)/3 — which is still > theta for
theta < 1/2, so the killer survives this variant too. (Measured cost exponent at
theta = 1/3: 0.510, 0.498, 0.490, 0.484 at 10^8 ... 10^14 against the asymptote 4/9, the
residual being ln C/ln Y with C ~ 3.4-3.6; a small log factor is not excluded.)

## 6. Which of the idea's clauses survive

- "the small-m terms are full parity problems" — **survives**; the m = 1 term is pi(Y)
  itself and items 2, 3, 5 show no variant undercuts it.
- "the large-m terms are counts over short ranges where the density is high and the parity
  is cheap" — **fails as a route**. Individually cheap, collectively not: that is the
  levelling of item 2. (Sieving the tail above M costs Y/M, which is Y^(1/2) only when
  M = Y^(1/2), i.e. the whole range.)
- "the balance point tells whether the top of the m-range can be traded for cheaper
  objects" — the balance point exists and the trade is **exactly even** at phi = theta
  (item 3), negative otherwise.

## 7. Out of scope, noted in one sentence

In the *window* form (the locator's real object) the m-decomposition asks for the m with
m^2 dividing one of the h window integers: there are only O(h) such pairs, but finding
them by the obvious route still touches all m <= sqrt(Y), which is the "cheap to evaluate,
expensive to locate" face already recorded at section 138(ii) — not pursued here.

## Registered clauses: 2 of 8 failed, both reported above

- **P3** failed in its numeric form (measured 0.539 against the registered 0.50 +- 0.01);
  the asymptotic claim holds and the discrepancy is exactly the registered constant.
- **P7** failed in half (autocorrelation and runs), which is what produced item 5.
- My statement of the S4 characterisation inside the hashed verdict said "squarefree
  kernel" and is **wrong** (377 failures of 1414); the corrected form, on the number of
  primes with odd exponent — equivalently lambda(k) — has 0 of 1414.
- P1, P2, P4, P5, P6, P8 held, held-out P8 included (0 failures, 200 random Y; bit mean
  0.4914 at 10^10).
