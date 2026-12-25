# gapH65: prior-art recall for the vertex/facet asymptotics (no web; memory + local grep)

Local grep (references/): Balog–Deshouillers appears only in Bárány's three surveys:
- lecture notes 2008, line 2302: "The limit, as R → ∞, of the average of r^(-2/3) f_0(P_r), on an interval [R, R+H], is determined by Balog and Deshouillers [6], and turns out to be 3.453..., (H must be large)."
- random-lattice-points survey 2008, line 997: "determined the limit ... on the interval r ∈ [R, R+H]. Here H slowly goes to infinity with R."
- Reference: Balog, A., Deshouillers, J.-M.: On some convex lattice polytopes. Number theory in progress, Vol. 2 (Zakopane 1997), 591–606, de Gruyter, Berlin 1999.
- Balog, Bárány: On the convex hull of the integer points in a disc, DIMACS Series 6 (1991), 39–44 (bounds 0.33, 5.55).
No local text mentions a closed form, integer vs real radii, or the method. Nothing local on hulls under a hyperbola.

(A) Disc constant. In print: B–D 1999 (title/venue high confidence via the surveys). Content as recalled (low–medium): they average over r in [R, R+H] (the survey's phrasing "r ∈ [R, R+H]" with "H slowly → ∞" matches a real-radius or integer-radius average; our section 79 shows integer radii behave differently, so if their average is over integers the limit statement must still be 3.453..., which our data at R = 2·10^4 do not reproduce for integer radii (3.4305) — so either their average is over real r / over N = r^2, or their 'H large' regime is H ≫ R where frozen directions unfreeze; cannot decide without the paper). Whether they gave the constant as an explicit integral or only numerically: not recalled. Overlap: same limit, our explicit formula 4I/π with I a union-of-arcs integral. Label: "new explicit formula for a known limit" until the paper is read; the value matches to all quoted digits.

(B) General K, constant (2I/π^2) Ω(K). Nothing recalled with an explicit constant for the integer hull of a general smooth body; Bárány–Larman 1998 (Proc. LMS) and the survey's Theorem 21.1 give orders only; Bárány's "Affine perimeter and limit shape" (Crelle 1997) and Bárány–Prodromou concern lattice polygons contained in K (maximal number of vertices ~ 0.881·(affine perimeter)... in the area-normalised form), a different object (not the integer hull of rK). Random-translate version: I recall no theorem "E f_0(I(rK + t)) ~ c Ω(K) r^(2/3)" with explicit c; random polytopes (Rényi–Sulanke, Bárány 1989) give c·Ω(K)·n^(1/3) with a different constant for the hull of n random points. Confidence medium. Label: new (constant and universality), modulo the unread B–D paper possibly treating general curves (low probability: title "some convex lattice polytopes").

(C) 3-d facet constant. Nothing recalled beyond orders (Bárány–Larman 1998; Theorem 21.1 holds for smooth C with κ bounded, constants depending on d and κ). Label: new.

(D) EMSS 2016 (Compositio): applications stated as recalled are Marklof's Frobenius conjecture and shapes of orthogonal lattices; nothing on integer hulls (high confidence). The glue-vector lemma dist(kσ, L)^2 ≥ 1 − {k^2/n}: a discriminant-form fact; may appear implicitly in lattice-glue literature (Conway–Sloane style) but not in this use. Label: new use.

(E) Pointwise disc. Only Balog–Bárány 1991 bounds recalled; no 'almost all r' asymptotic known to me (medium). Label: new (almost-all theorem), open (every r) — consistent with Bárány's 2008 statement that only the order is known pointwise.

(F) Hyperbola hull / primes. No literature recalled on the convex hull of lattice points under xy ≤ N (medium–high). Label: new.

Caveat: all 'not recalled' items are absence of recall, not evidence of absence; the B–D paper should be read before any publication claim.
