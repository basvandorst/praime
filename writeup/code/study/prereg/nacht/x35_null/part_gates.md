## Gates (before any control number; CYCLES_x35.md, cycle 0)
* Full enumeration over ALL residue choices (independent brute-force code, direct O(x^2) sums):
    x = 1024, z = 7 (105 choices):   mean sum_h E^2 = 127639.3907335   engine D+T3+T4 = 127639.3907295
    x = 1024, z = 11 (1155):         432769.9599535                    432769.9599541
    x = 2048, z = 13 (15015):        2348805.828603                    2348805.828605
  also band by band, the mean diagonal against w^2 sum S_z (x-h), and the mean of sum L_2^2 against my exact
  HL[sum L_2^2] (442467.0176794 against 442467.0176787).
* Random residues, tiny x: x = 4096, z = 31 (4000 realisations): +0.029 +- 0.041 percent of D; x = 4096, z = 101
  (2000 realisations through the full pipeline and the frozen script): eps_null = +0.077 +- 0.062 percent.
* FFT path against direct sums for single residue choices: equal to 12 digits.
* Real primes, full product: hl29z with z unset is byte-identical to X34's c2/hl32768.txt in exact mode and
  reproduces X29's cal/hl1048576.txt in MC mode (seed 51502) to 2e-12 (X34's own binary gives exactly my output;
  X29's file differs in the last digit, compiler flags).
