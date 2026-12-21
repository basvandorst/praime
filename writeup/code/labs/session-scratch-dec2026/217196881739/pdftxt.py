import re,zlib,sys
data=open(sys.argv[1],'rb').read()
out=[]
for m in re.finditer(rb'stream\r?\n(.*?)\r?\nendstream',data,re.S):
    try: s=zlib.decompress(m.group(1))
    except Exception: continue
    if b'TJ' not in s and b'Tj' not in s: continue
    txt=[]
    for t in re.finditer(rb'\[(.*?)\]\s*TJ|\((.*?)\)\s*Tj',s,re.S):
        if t.group(1) is not None:
            parts=re.findall(rb'\(((?:\\.|[^\\)])*)\)|(-?\d+\.?\d*)',t.group(1))
            w=b''
            for p,n in parts:
                if p: w+=p
                elif n and float(n)<-200: w+=b' '
            txt.append(w)
        else: txt.append(t.group(2))
    out.append(b' '.join(txt))
sys.stdout.write(b'\n'.join(out).decode('latin-1'))
