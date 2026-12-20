import collections, os, re
def lk(e,m):
    for k in range(1,e):
        if e%k==0 and m>1 and ((1<<k)-1)%m==0: return k
    return 0
def load(fn):
    rows=[]
    if not os.path.exists(fn): return rows
    for line in open(fn):
        f=line.split()
        if f[0]!='G': continue
        rows.append(dict(e=int(f[1]),P=int(f[2]),m=int(f[3]),k=int(f[4]),cls=int(f[5]),n=int(f[6]),
            minc=int(f[8]),maxc=int(f[9]),minl=int(f[11]),maxl=int(f[12]),mind=int(f[14]),maxd=int(f[15]),hok=int(f[17]),dens=[int(x) for x in f[19:]]))
    return rows
def hits(fn):
    out=collections.Counter(); lit_iso=[]
    if not os.path.exists(fn): return out, lit_iso
    for line in open(fn):
        out[line[0]]+=1
        if line.startswith('S') and 'lderr' in line:
            m=re.search(r'lderr=(\S+)',line)
            if float(m.group(1))<1e-13: lit_iso.append(line.strip())
    return out, lit_iso
def log(fn):
    if not os.path.exists(fn): return ''
    return ' | '.join(l.strip() for l in open(fn) if l.startswith(('pairs','max_conf','dbl_ref')) or 'KB' in l)
runs=['r13','r14_lift','r14_minus1','r14_sample','r15_lift','r15_sample','r16_lift','r16_minus1','r16_sample']
table=collections.defaultdict(lambda: dict(n=0,orb=0,corb=0,cn=0,litn=0,dens=collections.Counter(),dbl=0,bad=0))
for r in runs:
    for x in load(r+'.grp'):
        t=table[(x['e'],x['m'],x['k'],x['cls'],r.split('_')[-1] if '_' in r else 'all')]
        t['n']+=x['n']; t['orb']+=1
        if x['maxc']>0: t['corb']+=1
        if x['minc']>0: t['cn']+=x['n']
        if x['maxl']>0: t['litn']+=x['n'] if x['minl']>0 else 1
        if x['maxd']>0: t['dbl']+=x['n']
        if x['minc']!=x['maxc'] or not x['hok'] or x['mind']!=x['maxd']: t['bad']+=1
        for d in x['dens']: t['dens'][d]+=1
print("| e | m | k | class | run | reps | orbits (P,m) | orbits with confirmed pair | reps with confirmed pair | reps in orbits with double zero | orbit inconsistencies | denominators (orbits) |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|")
agg=collections.defaultdict(lambda:[0,0])
for key in sorted(table):
    e,m,k,cls,run=key; t=table[key]
    if run=='sample' and t['corb']==0 and t['dbl']==0 and t['bad']==0: 
        agg[(e,'sample')][0]+=t['n']; continue
    cname={1:'lift',2:'minus1',0:'other'}[cls]
    bad=[d for d in t['dens'] if k and (2*m*(e//k))%d]
    print(f"| {e} | {m} | {k} | {cname} | {run} | {t['n']} | {t['orb']} | {t['corb']} | {t['cn']} | {t['dbl']} | {t['bad']} | {dict(sorted(t['dens'].items()))}{' NOT dividing 2m(e/k): '+str(bad) if bad else ''} |")
    if run=='sample': agg[(e,'sample')][0]+=t['n']; agg[(e,'sample')][1]+=t['cn']
for e in (14,15,16):
    print(f"sample e={e}: reps {agg[(e,'sample')][0]} with confirmed pair {agg[(e,'sample')][1]} (orders with no pair, no double zero, no inconsistency folded in)")
print()
for e in (14,15,16):
    n=sum(t['n'] for k_,t in table.items() if k_[0]==e and k_[3]==1)
    c=sum(t['cn'] for k_,t in table.items() if k_[0]==e and k_[3]==1)
    bad=sum(1 for k_,t in table.items() if k_[0]==e and k_[3]==1 for d in t['dens'] if (2*k_[1]*(e//k_[2]))%d)
    print(f"HD4/HD3 e={e}: lift reps {n}, with confirmed pair {c} = {100*c/max(n,1):.3f}%; denominators violating 2m(e/k): {bad}")
print()
for r in runs:
    h,iso=hits(r+'.hit')
    print(r, dict(h), log(r+'.log'))
    for l in iso[:20]: print('   literal-but-spurious:', l)
