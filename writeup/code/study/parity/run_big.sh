#!/bin/bash
# Large validated runs of the C twin: pi(10^k) mod 2 against A006880, Q(10^k) mod 2 against A071172.
# usage: run_big.sh <binary> <outfile>
P=$1; OUT=$2; D=$(dirname "$0")/../../../data/study/parity
for k in 18 19 20 21 22; do
  x=1$(printf '0%.0s' $(seq 1 $k)); known=$(awk -v k=$k '$1==k{print $2}' $D/A006880_bfile.txt)
  echo "k=$k known_parity=$(( ${known: -1} % 2 )) $($P pi $x)" >> $OUT
done
for k in 26 28 30 32 34 36; do
  y=1$(printf '0%.0s' $(seq 1 $k)); known=$(awk -v k=$k '$1==k{print $2}' $D/A071172_bfile.txt)
  echo "k=$k known_parity=$(( ${known: -1} % 2 )) $($P q $y)" >> $OUT
done
echo done >> $OUT
