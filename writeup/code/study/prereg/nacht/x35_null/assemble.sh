#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
{
for f in part1.md part1b.md - draft_static.md - part_gates.md - part_c1.md part_c1_note.md - part_c6.md - part_meaning_a.md - part_c2_head.md - part_c2.md - part_c2b.md - part_c45.md - part_c7.md - part_c3.md - part_meaning.md part_next.md - draft_protocol.md - part_files.md; do
  if [ "$f" = "-" ]; then echo; elif [ -f $f ]; then cat $f; fi
done
} > RESULTS_x35.md
wc -l RESULTS_x35.md
