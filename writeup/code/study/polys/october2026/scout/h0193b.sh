for m in $(seq 2 400); do ./h0193 $m 2000000 | while read x n; do echo "$m $x $n"; done; done
