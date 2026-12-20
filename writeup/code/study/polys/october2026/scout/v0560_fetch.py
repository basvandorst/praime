import sys,html,re,subprocess
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
    t=subprocess.run(["curl","-s","-A","Mozilla/5.0","https://www.primepuzzles.net/puzzles/puzz_%d.htm"%n],capture_output=True).stdout.decode('latin-1')
    t=re.sub(r'(?is)<(script|style).*?</\1>','',t);t=re.sub(r'<[^>]+>',' ',t);t=html.unescape(t);t=re.sub(r'\s+',' ',t)
    t=t.split('Records | Conjectures')[0]
    print("=== %d (len %d)"%(n,len(t)));print(t[:1300]);print(" ..... ",t[-700:] if len(t)>2000 else "")
