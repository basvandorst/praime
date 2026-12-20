#!/bin/bash
# refresh /tmp/prime/STATUS.md every 15 min
cd /tmp/prime
while true; do
  { echo "# STATUS (auto, $(date '+%F %T'))"; echo; echo '## queue'; tail -5 queue.log 2>/dev/null; echo; echo '## runs (best score so far; params; progress)';
    for dir in runs/*/; do n=$(basename $dir); [ -f $dir/params.txt ] || continue; echo "### $n"; cat $dir/params.txt; grep '^\[' $dir/log.txt 2>/dev/null | tail -1 | cut -c1-160; echo "best lines: $(wc -l < $dir/best.txt 2>/dev/null) hits: $(wc -l < $dir/hits.txt 2>/dev/null) tasks done: $(wc -l < $dir/done.txt 2>/dev/null)"; sort -t= -k2 -n -r $dir/best.txt 2>/dev/null | head -2 | cut -c1-200; echo; done; } > STATUS.md.tmp && mv STATUS.md.tmp STATUS.md
  grep -q QUEUE_DONE queue.log 2>/dev/null && break
  sleep 900
done
