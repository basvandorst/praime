#!/bin/bash
cd /tmp/prime
LOG=queue.log
go(){ name=$1; cap=$2; shift 2; echo "$(date '+%F %T') START $name :: $*" >> $LOG; timeout $cap ./psearch2 --threads 2 --run $name "$@" > runs/$name.out 2>&1; h=$(grep -c HIT runs/$name/hits.txt 2>/dev/null); echo "$(date '+%F %T') END $name hits=$h $(grep -o 'best=[0-9]*' runs/$name/log.txt | tail -1)" >> $LOG; }
go rec_d3_N47_s1e5 1200 --N 47 --d 3 --Bsup 1e5 --rms 1e5 --limit 28 --mindeg --report 46
go rec_d3_N47_s3e5 3600 --N 47 --d 3 --Bsup 3e5 --rms 3e5 --limit 28 --mindeg --report 46
go rec_d4_N50_s1e5 1200 --N 50 --d 4 --Bsup 1e5 --rms 1e5 --limit 28 --mindeg --report 49
go rec_d4_N50_s3e5 3600 --N 50 --d 4 --Bsup 3e5 --rms 3e5 --limit 28 --mindeg --report 49
go rec_d3_N48_s3e5 3600 --N 48 --d 3 --Bsup 3e5 --rms 3e5 --limit 28 --mindeg --report 47
go rec_d4_N51_s3e5 3600 --N 51 --d 4 --Bsup 3e5 --rms 3e5 --limit 28 --mindeg --report 50
echo "$(date '+%F %T') PERDEG_DONE" >> $LOG
