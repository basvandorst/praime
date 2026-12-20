import sys, re, zlib
d = open(sys.argv[1], 'rb').read()
out = []
for m in re.finditer(rb'stream\r?\n', d):
    s = m.end(); e = d.find(b'endstream', s)
    try:
        t = zlib.decompress(d[s:e])
    except Exception:
        continue
    if b'TJ' not in t and b'Tj' not in t: continue
    txt = []
    for tj in re.findall(rb'\[(.*?)\]\s*TJ|\((.*?)\)\s*Tj', t, re.S):
        seg = tj[0] or tj[1]
        parts = re.findall(rb'\(((?:\\.|[^\\)])*)\)|(-?\d+\.?\d*)', seg)
        line = ''
        for p, n in parts:
            if p: line += p.decode('latin-1')
            elif n and float(n) < -200: line += ' '
        txt.append(line)
    out.append(' '.join(txt))
open(sys.argv[2], 'w').write('\n\n'.join(out))
