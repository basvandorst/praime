#!/bin/bash
ulimit -v 700000
cd /home/bas/tien-experimenten/ronde5/j_signs
n=$1
KS=$(python3 -c "
n=$n
print(' '.join('a:%d'%k for k in range(2,1<<n) if k%2==0 and bin(k).count('1')%2==0))")
./hlpred2 $n 1 $KS > allk_$n.txt
./hlpred2 $n 1 a:0 > k0_$n.txt
