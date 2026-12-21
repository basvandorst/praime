import re,os,collections
root='/home/bas/praime'
t=open(root+'/STUDY.md').read()
lines=t.split('\n')
# links
bad=[]
for i,l in enumerate(lines,1):
    for m in re.finditer(r'\]\(([^)\s]+)\)',l):
        u=m.group(1)
        if u.startswith('http'): continue
        p=os.path.join(root,u.split('#')[0])
        if not os.path.exists(p): bad.append((i,u))
print('BAD LINKS',bad)
# doubled words
for i,l in enumerate(lines,1):
    for m in re.finditer(r'\b(\w+)\s+\1\b',l):
        if m.group(1).isdigit(): continue
        print('DOUBLE',i,repr(l[max(0,m.start()-40):m.end()+40]))
# dup sentences
sent=collections.defaultdict(list)
for i,l in enumerate(lines,1):
    for s in re.split(r'(?<=[.;:])\s+',l):
        s=s.strip()
        if len(s)>50: sent[s].append(i)
for s,v in sent.items():
    if len(v)>1: print('DUPSENT',v,s[:150])
# paren balance
for i,l in enumerate(lines,1):
    a=l.count('(')-l.count(')')
    if a: print('PAREN',i,a)
# table column consistency
prev=None
for i,l in enumerate(lines,1):
    if l.startswith('|'):
        n=l.count('|')
        if prev is not None and n!=prev: print('TABLE',i,n,prev)
        prev=n
    else: prev=None
for w in ['TODO','XXX','??','{','}']:
    for i,l in enumerate(lines,1):
        if w in l and w in('TODO','XXX','??'): print('PH',i,w)
