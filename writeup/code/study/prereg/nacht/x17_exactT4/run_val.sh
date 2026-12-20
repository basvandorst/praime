#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x17_exactT4
ulimit -v 700000
for x in 16777216 67108864; do
  nice -n 10 ./hl17 $x 1024 424242 > val/hl17_$x.txt 2>/dev/null
  echo "$(date -u +%T) val $x" >> run.log
done
ROWS=1,3,15,105,1001,30000,1000000,9999991,20000000,33000000 nice -n 10 ./hl17x 67108864 1 > val/rows_hl7_67108864.txt
echo "$(date -u +%T) rows hl7" >> run.log
nice -n 10 ./rowcheck 67108864 1 3 15 105 1001 30000 1000000 9999991 20000000 33000000 > val/rows_chk_67108864.txt
echo "$(date -u +%T) rows chk" >> run.log
