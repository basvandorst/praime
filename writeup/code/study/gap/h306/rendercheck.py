import io,re,sys
p=sys.argv[1]; bad=[]
for i,line in enumerate(io.open(p,encoding='utf-8'),1):
    if not line.lstrip().startswith('|'): continue
    # walk the line, tracking whether we are inside a $...$ math span
    inmath=False; j=0; t=line
    while j < len(t):
        c=t[j]
        if c=='\\': j+=2; continue
        if c=='$': inmath = not inmath
        elif c=='|' and inmath: bad.append((i, t[max(0,j-40):j+40].strip())); break
        j+=1
print(f"{p}: rows where math crosses a cell boundary: {len(bad)}")
for i,ctx in bad[:10]: print(f"  line {i}: ...{ctx}...")
