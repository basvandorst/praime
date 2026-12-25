# Rung A1: the gap law given p mod z# (loops 186-187)

Notation: p prime, z a sieve level, M = z#, m_z = prod_{l<=z} l/(l-1), c_z = prod_{l>z} (1 - 1/(l-1)^2), f_z(d) = prod_{l>z, l|d} (l-1)/(l-2).

1. (proved) p + d can be prime only if gcd(p + d, M) = 1. The admissible offsets d_1 < d_2 < ... are a function of p mod M alone.
2. (derived, Hardy-Littlewood pair conjecture) P(p + d prime | p prime, p mod M) = q(d) = m_z c_z f_z(d) / ln p for admissible d.
   Local factors of the pair series for (n, n+d): l <= z, residues known, n and n+d both non-zero mod l: 1/(1-1/l) per member, the factor of n cancels in the conditional: l/(l-1).
   l > z, l not | d: (1-2/l)/(1-1/l)^2 = 1 - 1/(l-1)^2. l > z, l | d: (1-1/l)/(1-1/l)^2 = l/(l-1) = (1 - 1/(l-1)^2)(l-1)/(l-2).
   Check (proved): the mean of c_z f_z(d) over d is prod_{l>z} [l(l-2)/(l-1)^2][1 + 1/(l(l-2))] = 1, so the mean density on admissible sites is m_z/ln p, i.e. 1/ln p overall.
3. (heuristic: independence of the sites given p mod M) product law
   P_z(g = d_i | p mod M) = q(d_i) prod_{j<i} (1 - q(d_j)).
4. What the in-between conditioning adds (derived, HL k-tuples): the exact HL law is the inclusion-exclusion
   P(g = d_i) = sum_{T subset {d_1..d_{i-1}}} (-1)^|T| S_z(0, T, d_i) / (ln p)^(|T|+1),
   with S_z the tuple series conditioned on p mod M. The product law keeps only the pair factors with 0; it drops the factors for l > z dividing a difference d_j - d_k of two in-between sites (relative size about s^2 sum_{l>z} 1/l^2-type terms, zero on average). The size of what is dropped is measured exactly inside the model: cross-entropy of level z under level 97 minus self-entropy of level 97 (the ladder itself is the marginalisation of a higher level). At level z the drop is the whole gain of the higher residues; at fixed z the product law is NOT the HL marginal, and its self-entropy over-states the loss (4.34 self vs 4.22 CE at z = 2, 2.333 vs 2.330 at z = 31, cell 5e6).
5. Hit rate of the best guess (derived): the argmax is, up to f_z, the first admissible offset, so hit_z ~ q(d_1) ~ m_z c_z / ln p ~ e^gamma ln z / ln p for large z.
   m_7 c_7 = 4.375 * 0.9658 = 4.225; m_31 c_31 = 6.542 * 0.993 = 6.50.
   Plan correction: at p ~ 1e6 (ln p = 13.8): z = 7 gives 30.6 % (plan said 25 %: it used e^gamma ln 7 = 3.47 for the Mertens product, whose true value is 4.375); z = 31 gives 47 % (plan: 44 %). At 5.1e6: 27.3 % and 42.0 % predicted, 27.4 % and 42.2 % measured.
6. Saturation (derived inside the model): loss falls from 4.30 bits (exponential) to 2.33 (z = 31) and 1.85 (z = 97) at 5e6; hit grows like e^gamma ln z / ln p and the product law stops being meaningful where q -> 1, i.e. ln z ~ e^-gamma ln p, z ~ p^0.56: the Mertens/Buchstab mismatch (sieving to sqrt p overcounts by 2 e^-gamma); the ladder is only trusted for ln z << ln p.

Classical: HL pair/k-tuple conjecture, Gallagher (Poisson from HL), Cramér-Granville (e^gamma mismatch), admissibility. Ours: the explicit residue-conditional ladder P_z with no constant, the data-free prediction of its log-loss and hit rate through the level-97 reference on integers coprime to 97#, and the registered test.
