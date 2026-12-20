import sys,re,html,subprocess
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
    r=subprocess.run(['curl','-sL','-m','30','-A','Mozilla/5.0',f'https://www.primepuzzles.net/puzzles/puzz_{n}.htm'],capture_output=True)
    t=r.stdout.decode('latin-1')
    t=re.sub(r'(?is)<(script|style).*?</\1>','',t)
    t=re.sub(r'<[^>]+>',' ',t); t=html.unescape(t); t=re.sub(r'\s+',' ',t)
    print(f'=== {n} ===\n{t[:int(sys.argv[3])]}\n')
