import sys,re,html,subprocess
for n in range(int(sys.argv[1]),int(sys.argv[2])):
    t=subprocess.run(['curl','-sL','--max-time','20','https://www.primepuzzles.net/puzzles/puzz_%d.htm'%n],capture_output=True).stdout.decode('latin-1')
    t=re.sub(r'(?is)<(script|style).*?</\1>','',t); t=re.sub(r'<[^>]+>',' ',t); t=html.unescape(t); t=re.sub(r'\s+',' ',t)
    i=t.find('Puzzles Puzzle'); print(n,len(t),t[i:i+500]); print()
