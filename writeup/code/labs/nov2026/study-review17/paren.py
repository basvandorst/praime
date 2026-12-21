import re
L=open('/home/bas/praime/STUDY.md').read().split('\n')
for i,l in enumerate(L,1):
    s=re.sub(r'\[[^\]]*\]\([^)]*\)','',l) # drop links
    a=s.count('(')+s.count('[')-s.count(')')-s.count(']')
    if a: print(i,a)
