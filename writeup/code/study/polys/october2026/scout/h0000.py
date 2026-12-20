import sys,re,subprocess,html
for n in sys.argv[1:]:
    t=''
    for name in (f"puzz_{int(n):03d}.htm",f"puzz_{int(n)}.htm"):
        r=subprocess.run(["curl","-sL","--max-time","20","https://www.primepuzzles.net/puzzles/"+name],capture_output=True)
        t=r.stdout.decode('latin-1')
        if len(t)>2000 and 'Not Found' not in t[:500]: break
    t=re.sub(r'(?is)<(script|style).*?</\1>','',t)
    t=re.sub(r'<[^>]+>',' ',t); t=html.unescape(t); t=re.sub(r'[ \t\r]+',' ',t); t=re.sub(r'\n\s*\n+','\n',t)
    print(f"===== {n} ({len(t)}) =====");H=int(__import__("os").environ.get("H","2000"));T=int(__import__("os").environ.get("T","2500"));print(t if len(t)<H+T else t[:H]+"\n[...]\n"+t[-T:])
