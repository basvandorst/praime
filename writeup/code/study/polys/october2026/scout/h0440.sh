#!/bin/sh
curl -s --max-time 20 https://www.primepuzzles.net/puzzles/puzz_$1.htm | iconv -f latin1 -t utf-8 | perl -0777 -pe 's/<style.*?<\/style>//gis; s/<!--.*?-->//gs; s/<[^>]*>//g; s/&nbsp;/ /g; s/&amp;/&/g; s/&lt;/</g; s/&gt;/>/g; s/[ \t\r]+/ /g; s/\n\s*\n+/\n/g' | sed -n '/Problems & Puzzles:/,/Records |/p' | head -c ${2:-3000}
