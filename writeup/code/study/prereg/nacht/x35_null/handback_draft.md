X35 report: null control of the sum_h E^2 pipeline

Control. Random sieve: for every odd prime l <= z one uniform random residue class is removed from the odd n <= x,
survivors get the constant weight w = 2 prod l/(l-1); z = x^0.56 so that w = ln x (z = 719 .. 5153 for 2^17 .. 2^22).
Truncated HL is exact in expectation, so c_null = K_first_null = eps_null = 0. Same code path: null35.c is X34's
energy5.c with only the input changed; hl29z.c is X34's hl29.c with every prime product cut at z (37 changed lines,
original path when z is unset); exact T4 up to 2^19, MC/GREG (K = 2048, crossfit bands) from 2^20; X34's estimator
of c, K_first, r, eps and the band split.

Gates. Full enumeration of all residue choices (x = 1024/2048, z = 7, 11, 13; 105, 1155, 15015 choices): ensemble
mean of sum E^2 equals the truncated engine's D + T3 + T4 to 1e-11, also per band; random residues at x = 4096
(z = 31, 101) agree within 0.04 - 0.06 percent of D; FFT path = direct sums; with the full product hl29z is
byte-identical to X34's hl32768 (exact) and reproduces X29's hl1048576 (MC) to 2e-12.
