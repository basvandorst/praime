# The Hardy-Littlewood correction to the level-z product gap law (loops 242-243, fork gapH4)

Notation as in gap/a1: p prime, r = p mod z#, L = ln p, m_z = prod_{l<=z} l/(l-1), phi(x) := c_z f_z(x) = prod_{l>z} [ l/(l-1) if l | x, else 1 - 1/(l-1)^2 ],
q(t) = m_z phi(t)/L, B = B(r, d) = {t in (0, d) : gcd(p + t, z#) = 1} the in-between admissible offsets.

## 1. The exact Hardy-Littlewood conditional law (classical in substance: Hardy-Littlewood k-tuples, Gallagher, Odlyzko-Rubinstein-Wolf)

(derived, HL) For a set H = {0} u T u {d} of k+1 distinct offsets, all admissible given r for l <= z,
   P(p + h prime for all h in H \ {0} | p prime, r) = (m_z/L)^k prod_{l>z} (1 - nu_l(H)/l) / (1 - 1/l)^(k+1),
nu_l(H) = number of distinct residues of H mod l. Proof: the HL density of the (k+1)-tuple is S(H)/L^(k+1), S(H) = prod_l (1 - nu_l/l)/(1-1/l)^(k+1);
conditioning on r replaces each factor l <= z by (l/(l-1))^k (the k extra members are each in one of the l-1 allowed classes, the member p cancels),
which is exactly the admissibility of T u {d} given r (the factor is 0 when a member is not admissible: non-admissible T drop out).
This is point (i) of the brief: the l <= z part of the singular series IS the residue pattern of the product law.

(proved, inclusion-exclusion) P(g = d | p prime, r) = sum_{T subset B} (-1)^|T| P(T u {d} all prime | p, r). Only T inside B contribute (the others have a
member that is composite by r). With the HL input this is the "HL law at level z", HL_z(d | r). Sum over d of HL_z = 1.0000 (z = 31) and 1.0005 (z = 7,
with the fallback for |B| > 20) on three primes near 4.6e6 (hl.py sanity run).

## 2. The structure of the l > z factors (derived; each step checked numerically in hl.py / check.py)

For a prime l > z and a set H with k+1 members, write the factor as a product of pair factors times a genuine k-point remainder:
   (1 - nu_l/l)/(1-1/l)^(k+1) = prod_{pairs {u,v} in H} phi_l(v - u) * (1 + delta_l(H)),   phi_l(x) = l/(l-1) if l | x else 1 - 1/(l-1)^2.
Three points {0, t, d} (exact algebra):
 - l divides none of t, d, d-t (nu = 3):   1 + delta = (l-3)(l-1)^3 / (l (l-2)^3) = 1 - 2/l^3 + O(1/l^4)    (at l = 37: 0.99995)
 - l divides exactly one of them (nu = 2): 1 + delta = (l-1)^2 / (l (l-2)) = 1 + 1/(l(l-2))
 - l divides all three (nu = 1, l | gcd(t, d)): 1 + delta = (l-1)/l = 1 - 1/l    (first order, but needs l > z dividing two offsets below d: rare)
So: to order 1/l^2 the tuple series is the product of its pair factors; the genuine 3-point part is O(sum_{l>z} 1/l^3) except for the rare
l | gcd(t, d). (ii) of the brief: the first-order (1/l) content of the l > z factors is entirely in the pair factors phi, and phi(x) with x = d - t or
t' - t (differences between in-between sites) is what the product law lacks.

## 3. The correction law (derived) and its size

Dropping every delta gives the ALL-PAIRS law
   PW_z(d | r) = q(d) sum_{T subset B} (-1)^|T| prod_{t in T} q(t) prod_{pairs {u,v} in T u {d}} phi(v - u),
and the product law is PW with every phi(v - u) replaced by 1: PROD_z(d | r) = q(d) prod_{t in B} (1 - q(t)).
One in-between site (|B| = 1): HL_z/PROD_z = (1 - q(t) phi(d-t)) / (1 - q(t)) = 1 + q(t) (1 - phi(d-t)) / (1 - q(t)).
   z = 31: q ~ 0.42 at 5e6, phi = c_31 = 0.993 when no l > 31 divides d - t: ratio 1.0049 (measured 1.00485 in hl.py on 4600007, d = 14).
   z = 7:  q ~ 0.27, c_7 = 0.966: ratio 1.013 when 11, 13, ... do not divide d - t; below 1 when they do (phi = 11/10 * ... > 1).
q is NOT small (0.27-0.42), so an expansion in q is useless (the brief's "first order in in-between sites" formula fails at |B| >= 2:
1.014 against the exact 1.0037 at |B| = 3); the exact-in-q form is the alternating sum above, which is what hl.py computes.
Mean of phi over its argument is 1 (gap/a1, proved), so the correction has mean zero over the arithmetic of d - t and enters the log-loss at
second order: predicted PROD - HL = +0.0009 (5e6..8e6) to +0.0032 bits (4e9) at z = 7 and 0.0000 at z = 31 (predict.py, Monte Carlo under the
level-97 law); measured +0.0019 / +0.0039 and +0.0002 / +0.0003 bits.

## 4. The sentence of gap/a1 is false; the correct statement

gap/a1 wrote: "at level z the drop [of in-between tuple factors] is the whole gain of the higher residues." Derivation: the loss of a correct
conditional law equals the conditional entropy; the gain of the residues in (z, z'] is I(g ; p mod primes in (z, z'] | p mod z#) = H(g | z) - H(g | z'),
which is 0.65-0.70 bits for 7 -> 31; the product law's defect at level z is KL(HL_z || PROD_z), which section 3 predicts at 0.001-0.004 bits.
The two quantities are unrelated in size. Registered and confirmed (16/16): HL_7 - HL_31 = 0.707 (cell 1) and 0.657 bits (cell 2); PROD - HL = 0.0019
and 0.0039 bits at z = 7, 0.0002 and 0.0003 at z = 31. Corrected sentence: "the product law at level z is the Hardy-Littlewood conditional law
up to the pair factors between in-between sites, worth 0.002-0.004 bits at z = 7 and under 0.001 at z = 31; the gain of the higher residues is
information, not a modelling defect." Why a1 saw a self-entropy / cross-entropy mismatch: the product law's own entropy (4.34 at z = 2) exceeds its
cross-entropy on data (4.22) because the data come from a law with lower entropy (more residue structure), not because of dropped tuple factors.

## 5. Status labels

Proved: inclusion-exclusion identity; the pair/3-point algebra of section 2; mean phi = 1 (a1). Derived (HL input): the conditional tuple law, the
all-pairs law, the size of the correction. Computed/registered: PW = HL to < 0.0002 bits (3-point deltas negligible), the losses and differences on
two fresh cells, 16/16 clauses. Heuristic: the stand-in sampler (level-97 product law on 97-rough integers) as the reference for the data-free prediction.
Classical: HL k-tuples, Gallagher, Odlyzko-Rubinstein-Wolf (gap distribution from HL by inclusion-exclusion), Cramer-Granville.
Ours (no prior-art search): the residue-conditional form, the pair-factor structure of the correction with its exact 3-point algebra, the size law
(mean-zero, second-order, 10^-3 bits), the registered test, and the refutation of the a1 sentence.
