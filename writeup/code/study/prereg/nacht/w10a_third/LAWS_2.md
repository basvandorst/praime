# W10a LAWS_2: direct simulation from the HL_D sieve model, registered 2026-12-17, still before any D >= 15 observation

Files opened since LAWS_1: none of W8b's test/, test2/, test3/, train2/irr_15|16 (same list as LAWS_1 plus nothing).
Generator hlmodel.c: for every degree k >= D keep each polynomial with no irreducible factor of degree <= D0 with
probability I(k)/#survivors (xorshift seed 1); degrees < D are the true primes. Class statistics as in third.c.
Moduli: all for D = 13..15, every 2nd prime modulus for D = 16, every 4th for D = 17 (integer order). Deficit of the
model relative to W8b's ST on the same moduli: hl_predictions.txt (hlpred.py).

Diagnostic (training D = 13): within-group excess third cumulant eps at j = 5 grows with the sieve level,
D0 = 4, 5, 6, 7: .0210, .0375, .0432, .0434 (true primes .0455). Low sieve levels miss it: the excess third cumulant is
an HL local-correlation effect carried by primes of degree up to ~D/2, not by the smallest primes alone.
Direct E from the D0 = 6 model is not accurate enough (D = 14: closes 33 percent of the j = 5 gap); D0 = 7 is used.
Training closure (D0 = 7): D = 14: j4 62, j5 77, j6 52 percent (degrees 14, 15 are exact there; D = 13: 46, 62, 76).

Predictions P_HL7 (deficit vs ST, same moduli): D=15: j3 .0003 j4 .0171 j5 .0444 j6 .1146;
D=16: j3 .0021 j4 .0099 j5 .0407 j6 .0780; D=17: j3 .0005 j4 .0108 j5 .0284 j6 .0735.
H1 P_HL7 closure (d_HL7 / d_obs, observed deficit over all moduli) lies in [0.35, 0.95] at j = 4 and j = 6 for
   D = 15, 16, 17 (blind) and at j = 5 (not blind: j = 5 deficits were in the task prompt).
H2 P_HL7 explains less than F4 and less than the observed gap: d_HL7 < d_obs in all 9 cells j = 4..6.
54345b4601ea6b8bad2f8395db913a333db205b8c28b1e695913b128b1266d06  hlmodel.c
09c5abb5290ce011ef9f0af9b0e0bc3f92e757b10c440f691e49e7de1050b442  hlpred.py
da5a066667c285808f9df363f57cc9181cdc338515b16bea1bdcf7419e948aca  hl_predictions.txt
48d1c2a673b235a982ba7b670c86f9e63dbb155cd0e0ce8a4167c26939648506  hl_13_d4.txt
5e29f2dea7c5ca77ab3634a1a175b15d1c339c734293d305ac3bb1a009555867  hl_13_d5.txt
94fb852cfb1f79163fed5a6595b587045bf6bf1ea621a9ee34a7cbc69d4a7784  hl_13_d6.txt
1ac81489d84319f47a8cdc00a6d1c99f1469b42f9c2b07345c8f677e28b81daa  hl_13_d7s2.txt
b0132ba5519945c04eca642d9ec09dd829f2f5bd676a8f41e511c5373fee8599  hl_13_d7.txt
b7c2e182b0d576b277f6f4a9e5d651b37b78b87f649f167e457cefe19986f93a  hl_13_d9.txt
7bf63fde6a4e039e76f8a9881c7c0c41315366dda3c23d113e63a37067390b5c  hl_14_d6.txt
719fe6340a1f46618fbf951639ac6f72569ce7910452a5cc420bd5a7fd336bdd  hl_14_d7.txt
318d10f89af5059ef44554bd9eefdec426a1e4ed8d2dc3cf65209067c86f45d8  hl_15_d6.txt
02ba8452e1001af09a0a3bc4e16ac2ce601933a690b4553e18ede2aec9bbd4da  hl_15_d7.txt
a78cad70634b570fa06ed9aa37e5e4b2d92ef453d34fb3b3cff8330616984efd  hl_16_d6.txt
bd52197ec2c809b88a7d3ecc0a50739588447eb3aff4835aaf5a03054c08df0f  hl_16_d7.txt
7dbd902489ec6bb4e1c793e8cb20845c3fd8eb81b6009a8a90e3ed2950ed8e6a  hl_17_d6.txt
7b309251478f05b29069a33dd2166a7281685f8e7f41c7acb4e5b36d3d548c07  hl_17_d7.txt
