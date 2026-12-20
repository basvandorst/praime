import sys,html,re,urllib.request
for n in sys.argv[1:]:
    req=urllib.request.Request(f"https://www.primepuzzles.net/puzzles/puzz_{n}.htm",headers={"User-Agent":"Mozilla/5.0"})
    t=urllib.request.urlopen(req,timeout=20).read().decode('cp1252','replace')
    t=re.sub(r'(?is)<(script|style).*?</\1>','',t); t=re.sub(r'(?i)<br\s*/?>|</p>|</tr>|</div>|</h\d>|</li>','\n',t); t=re.sub(r'<[^>]+>','',t); t=html.unescape(t); t=re.sub(r'[ \t\xa0]+',' ',t); t=re.sub(r'\n\s*\n+','\n',t)
    print(f"=== {n} ===\n"+t[:9000])
