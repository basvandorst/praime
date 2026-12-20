#!/bin/sh
for n in "$@"; do for u in $(printf "puzz_%03d.htm puzz_%d.htm" $n $n); do
t=$(curl -s -A "Mozilla/5.0" https://www.primepuzzles.net/puzzles/$u | python3 -c "import sys,re,html;s=sys.stdin.buffer.read().decode('latin-1');s=re.sub(r'(?is)<(script|style).*?</\1>','',s);s=re.sub(r'<[^>]+>',' ',s);s=html.unescape(s);s=re.sub(r'\s+',' ',s);s=re.sub(r'Records \| Conjectures.*','',s);print(s if 'Not Found' not in s[:300] else '')")
if [ -n "$t" ]; then echo "$t" | cut -c1-${LIM:-8000}; echo; break; fi; done; done
