#!/bin/bash
# Pre-registered test of Mobius randomness beyond the computed range (RESEARCH.md section 3).
# Samples x log-uniformly in [10^21, 10^22.5], computes M(x) mod 3 (parity m3) and M(x) mod 2 (= Q(x) mod 2,
# parity q), and also M(2x) mod 6 for the pair test.  One line per sample: x  r3  r2  r3(2x)  r2(2x).
# Prediction, written before the run (21 Dec 2026): the residue mod 6 is uniform over the six classes
# (chi-square with 5 degrees of freedom below 11.07 at the 5 % level), and the pair (M(x), M(2x)) mod 6
# shows no dependence (chi-square of the 6 x 6 table with 25 degrees of freedom below 37.65).
# Usage: sample_mod6.sh BINARY OUTFILE NSAMPLES SEED
B=$1; OUT=$2; N=${3:-150}; SEED=${4:-1}
python3 - "$N" "$SEED" <<'EOF' > "$OUT.xs"
import random, sys
n, seed = int(sys.argv[1]), int(sys.argv[2])
rng = random.Random(seed)
for _ in range(n):
    e = rng.uniform(21, 22.5)
    print(int(10 ** e))
EOF
while read x; do
  x2=$(python3 -c "print(2*$x)")
  r3=$(nice $B m3 $x | sed -E 's/.*mod 3 = ([0-9]).*/\1/')
  r2=$(nice $B q $x | sed -E 's/.*mod 2 = ([0-9]).*/\1/')
  s3=$(nice $B m3 $x2 | sed -E 's/.*mod 3 = ([0-9]).*/\1/')
  s2=$(nice $B q $x2 | sed -E 's/.*mod 2 = ([0-9]).*/\1/')
  echo "$x $r3 $r2 $s3 $s2" >> "$OUT"
done < "$OUT.xs"
echo done >> "$OUT"
