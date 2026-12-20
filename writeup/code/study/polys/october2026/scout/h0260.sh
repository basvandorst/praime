#!/bin/bash
curl -s --max-time 30 https://www.primepuzzles.net/puzzles/puzz_$1.htm | python3 -c "import sys,re,html;s=sys.stdin.buffer.read().decode('latin-1');s=re.sub(r'(?is)<(script|style).*?</\1>','',s);s=re.sub(r'(?i)<br>|</p>|</tr>|</h\d>',' \n',s);s=re.sub(r'<[^>]+>',' ',s);s=html.unescape(s);s=re.sub(r'[ \t\r]+',' ',s);s=re.sub(r'\n\s*\n+','\n',s);print(s)"
