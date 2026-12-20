#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
if ! tail -3 c1/q1.log | awk '/q1 core end/{f=1} END{exit !f}'; then echo "core not finished"; exit 1; fi
P=$(cat pid_q1.txt)
C=$(ps -o pid= --ppid $P)
G=""; for c in $C; do G="$G $(ps -o pid= --ppid $c)"; done
GG=""; for g in $G; do GG="$GG $(ps -o pid= --ppid $g)"; done
echo "killing q1 $P children $C grandchildren $G $GG"
kill $P 2>/dev/null
for p in $C $G $GG; do kill $p 2>/dev/null; done
echo "$(date -u +%T) q1 stopped by PID after core end (optional extensions moved to q1x.sh, run after q2 and q3)" >> c1/q1.log
rm -f c1/hlex_262144_31.txt
nohup ./q_all.sh > q_all.out 2>&1 &
echo $! > pid_qall.txt
echo "q_all started pid $(cat pid_qall.txt) at $(date -u +%T)"
