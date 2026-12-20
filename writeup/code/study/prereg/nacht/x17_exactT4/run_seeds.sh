#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x17_exactT4
ulimit -v 700000
one() {
  nice -n 10 ./hl17 $1 $2 $3 2>/dev/null | grep -E '^d4(_est|_se|w_est|w_se|cf_est|cf_se) ' | awk -v x=$1 -v k=$2 -v s=$3 'BEGIN{printf "%s %s %s",x,k,s}{printf " %s %s",$1,$2}END{print ""}' >> seeds17b.txt
}
for x in 65536 131072 262144 524288; do
  for s in $(seq 1 40); do one $x 1024 $((s*1000003)); done
  echo "$(date -u +%T) seedsB $x" >> run.log
done
