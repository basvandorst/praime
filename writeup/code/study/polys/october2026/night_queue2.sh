#!/bin/bash
# waits for the first queue to reach its last item, replaces it with the degree-5 sup-body lottery (direct 59-of-59 attempt)
cd /tmp/prime
while ! grep -q "START f_d7_n50" queue.log; do sleep 60; done
sleep 5; pkill -f "run f_d7_n50" ; sleep 3
echo "$(date '+%F %T') START lottery_d5_sup3e5 (replaces f_d7_n50)" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup3e5 --N 59 --d 5 --Bsup 3e5 --rms 3e5 --limit 28 --report 45 > runs/lottery_d5_sup3e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup3e5 exit=$?" >> queue.log
echo "$(date '+%F %T') START lottery_d5_sup5e5" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup5e5 --N 59 --d 5 --Bsup 5e5 --rms 5e5 --limit 28 --report 45 > runs/lottery_d5_sup5e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup5e5 exit=$?" >> queue.log
echo "$(date '+%F %T') QUEUE2_DONE" >> queue.log
