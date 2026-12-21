#!/bin/bash
# usage: chk.sh N...   prints N, writeup?, hits in IDEAS/README/FINDINGS/FACTS/STUDY
cd /home/bas/praime
for n in "$@"; do
  w=-; [ -f writeup/$n.md ] && w=W
  h=""
  for f in IDEAS.txt README.md FINDINGS.txt FACTS.md STUDY.md; do
    c=$(grep -c -E "([Pp]uzzles?|puzz_0*|^| )$n([^0-9]|$)" $f 2>/dev/null | head -1)
    c2=$(grep -c -E "[Pp]uzzles? *$n([^0-9]|$)|puzz_0*$n\.htm|\b$n:|\[$n\]|\| *$n *\|" $f)
    [ "$c2" -gt 0 ] && h="$h ${f%%.*}:$c2"
  done
  echo "$n $w$h"
done
