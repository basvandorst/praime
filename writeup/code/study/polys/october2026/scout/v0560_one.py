import sys,html,re,subprocess
n=int(sys.argv[1]);a=int(sys.argv[2]);b=int(sys.argv[3])
t=subprocess.run(["curl","-s","-A","Mozilla/5.0","https://www.primepuzzles.net/puzzles/puzz_%d.htm"%n],capture_output=True).stdout.decode('latin-1')
t=re.sub(r'(?is)<(script|style).*?</\1>','',t);t=re.sub(r'<[^>]+>',' ',t);t=html.unescape(t);t=re.sub(r'\s+',' ',t)
print(t[a:b])
