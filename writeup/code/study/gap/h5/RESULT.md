# Result (fork gapH5): what the residue wheel leaves to the lattice parity

Proposition (proved identities 1-3 of DERIVATION.md, checked 400/400; sizes derived in 4-5 and measured in 6).
For a window W = (p, p+h] and a level z with z^2 < p:
   PP(W) ≡ R_z(residues of p modulo u^2, u <= z; h) + L_z(W)   (mod 2),
   L_z(W) = #{(n, u): n in W, z < u < sqrt n, gcd(u, n/u) = 1}.
R_z is explicit from the residues. L_z is the number of unitary splits of window numbers with both halves above z.
Its expected size is h ln x (1/2 - theta) for z = x^theta (h ln x/12 at theta = 5/12; measured 31.7, 40.9, 49.2 per
window of length ln x at 1e8, 1e9, 1e10 against 27.6, 36.3, 44.1 leading order). Of these, the splits of z-rough n are
exactly the semiprimes of W with both factors above z: 0.337 h/ln x of them at theta = 5/12 (measured 0.36, 0.30,
0.33 per window against 0.33, 0.34, 0.34). The rest are splits of numbers the wheel already knows to be composite.

Reading. The wheel and the lattice parity read the same residues: the wheel strikes the candidates with a factor <= z,
the identity strikes the rows a <= z of the shell, 5/6 of all shell points at z = x^(5/12). What the parity count adds
beyond the wheel is L_z mod 2: about (ln x)^2/12 lattice points for one gap, which the engine locates by a global count
of cost x^(5/12). The part of L_z that decides the question (which rough window numbers are composite) is about one
third of a point per gap: the semiprime splits. For a rough n, deciding whether it has a split is primality testing it
(polylog per number); the parity route pays x^(5/12) for the parity of all splits at once.

Sharp form of the obstruction: the lattice route pays a power of x for information that is local (a few splits of a
few numbers) and that candidate tests give in polylog; candidate-free means global, and every exact route so far
(hull, zeros, Voronoi, F_q[t] characters) is global. What would have to break: a count of the shell's points with
a > z, restricted to a window, whose cost is in the number of those points (ln^2 x) and not in the range (x^c).
Nothing in the hull walk does that: section 4 showed the rough shell points are ordinary hull vertices that nothing
marks before the walk reaches them. Assumption to break next: that the a > z rows are read one by one; a formula for
the parity of L_z in terms of multiplicative data of the window numbers (Swan-type: in F_q[t] the parity of omega is
the discriminant symbol) would be local; over Z the parity of omega(n) is Liouville, with no local formula known.

Classical: identity 1 (prime powers via 2^omega), Möbius over squares, divisor-sum averages, Buchstab. Ours (no
prior-art search): the split R_z + L_z with the unitary-divisor reading, the sizes 5/6 and h ln x/12, the semiprime
count 0.337 h/ln x, and the "local versus global" statement.
