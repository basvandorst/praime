import re, zlib, sys
data = open(sys.argv[1], 'rb').read()
out = []
for m in re.finditer(rb'stream\r?\n(.*?)\r?\nendstream', data, re.S):
    try:
        s = zlib.decompress(m.group(1))
    except Exception:
        continue
    for tj in re.findall(rb'\[(.*?)\]\s*TJ|\((.*?)\)\s*Tj', s, re.S):
        chunk = tj[0] or tj[1]
        parts = re.findall(rb'\(((?:\\.|[^\\)])*)\)|(-?\d+\.?\d*)', chunk)
        line = ''
        for p, n in parts:
            if p:
                line += p.decode('latin-1')
            elif n and float(n) < -200:
                line += ' '
        out.append(line)
print('\n'.join(out))
