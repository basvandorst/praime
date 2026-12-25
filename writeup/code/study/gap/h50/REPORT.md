REPORT gapH50 (3-d facet constant, exact per direction), loops 462-467, 15:49 UTC. Scratch only, no git.

Exact criterion (proved, verified): facet with primitive normal v iff the first non-empty lattice plane
(coset m w + L_v, m = floor(r|v|) downwards) holds 3 non-collinear points. Per-direction sum = Qhull f_2
exactly: 2756 = 2756 (r 60.0003), 5180 = 5180 (90.0003), 11348 = 11348 (150.0003).

Which phase matters: fixing the torsion phases m0 at r = 70 and randomising the depth phase phi gives
0.515 +- 0.004 over six seeds, 6 % above the real average 0.480-0.484: the 10 % radius-to-radius scatter
of f_2 lives in the torsion phases (correlated through r), not in {r|v|}.

Model (exact L_v, sigma_v; m0 uniform mod |v|^2, phi uniform): 0.4802 (r 70), 0.4830 (120), 0.4862 (240),
0.4891 (1000), 0.4901 (3000), se ~0.001. At r = 70 real averages: 0.4801 +- 0.0046 (120 random real radii)
and 0.4839 +- 0.0023 (h44). The model is the finite-r law.

Shell averages at fixed mu (T = 20 / 40 / 80 / 160 vs Haar): mu 0.2: 0.01548 / 0.01625 / 0.01658 /
0.01668 vs 0.01656 +- 0.00029; mu 0.5: 0.1889 / 0.1878 / 0.1885 / 0.1883 vs 0.1890 +- 0.0020; mu 1:
0.4306 / 0.4273 / 0.4281 / 0.4284 vs 0.4273 +- 0.0025; mu 2: 0.6323 / 0.6313 / 0.6311 / 0.6316 vs
0.6338 +- 0.0024. Converges to Haar; only mu = 0.2 shows a deficit (7 % at T = 20, 2 % at 40, gone at 80),
beta_T ~ 1-2 in T. The finite-r deficit of C_3 comes from normals |v| <~ 30.

Corrected law: f_2(rB) = C_3(r) Omega_3 with C_3(r) rising; fit a - b r^(-beta) over the five model
values: a = 0.4911 +- 0.0014, beta = 0.64 +- 0.27 (beta fixed 1/2: a = 0.4920 +- 0.0006); Haar 0.4942 +- 0.0026
consistent at ~1 sigma. Limit = Haar is supported, not proved (needs equidistribution of the joint
(shape, torsion translation) over shells: the 3-d Hypothesis S, measured here; 2-d analogue proved in h45).

Registered test (sha c3deb845..., 15:33:44 UTC, before the radii were drawn): 120 random real radii in
[1000, 1200], exact counts: mean 0.4894 +- 0.0008 (per-radius sd 1.9 %). C1 (in [0.477, 0.501]) PASS;
C2 (below Haar 0.4942) PASS at 5.8 sigma; C3 (exactness at r = 150) PASS. Model 0.4891: 0.4 sigma.
Cap |v|^2 <= 25000 misses 0.11 % of facets (21 radii redone with cap 60000; largest facet normal
|v|^2 = 54122): corrected mean 0.4899, conclusions unchanged.

Labels: criterion proved + verified (3/3 exact); model = finite-r law: computed (registered 3/3);
limit 0.494: supported (one sigma), equidistribution measured not proved.
Files: facets.c (exact/phi/shell/model), hull3.py, haar_ref.py, haar02.py, run2-6.sh/.log, radii*.txt,
PREDICTION.txt, REGISTERED.sha256, DERIVATION.md. 196 KB.
