import sys,re,html,subprocess
for n in sys.argv[1:]:
    t=subprocess.run(['curl','-sL','--max-time','20','https://www.primepuzzles.net/puzzles/puzz_%s.htm'%n],capture_output=True).stdout.decode('latin-1')
    t=re.sub(r'(?is)<(script|style).*?</\1>','',t); t=re.sub(r'<[^>]+>',' ',t); t=html.unescape(t); t=re.sub(r'\s+',' ',t)
    print('=====',n,len(t)); print(t[:int(sys.argv[0:1] and 1800)])
