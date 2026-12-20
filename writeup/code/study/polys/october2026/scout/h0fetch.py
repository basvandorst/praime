import sys,re,html,urllib.request
n=sys.argv[1]; head=int(sys.argv[2]) if len(sys.argv)>2 else 2500; tail=int(sys.argv[3]) if len(sys.argv)>3 else 1500
t=urllib.request.urlopen(f'https://www.primepuzzles.net/puzzles/puzz_{n}.htm',timeout=20).read().decode('latin-1')
t=re.sub(r'(?s)<(script|style).*?</\1>','',t);t=re.sub(r'<[^>]+>',' ',t);t=html.unescape(t);t=re.sub(r'[ \t\r]+',' ',t);t=re.sub(r'\n\s*',' ',t)
print(f"=== {n} len={len(t)}")
if len(t)<=head+tail: print(t)
else: print(t[:head]); print(' ..... '); print(t[-tail:])
