tr={}
for l in open('scanA_train.txt'):
    p=l.split(); tr[(p[0][2:],p[1][2:])]=p[2]
ex=0;I0bad=0;mixbad=0;dotbad=0;n={'f':0,'x':0,'.':0};i0cells=0
for l in open('test3/A.txt'):
    if l.startswith('DONE'): continue
    p=l.split(); A,c,m=p[0],p[1],int(p[2]); d=dict(kv.split('=') for kv in p[3:]); P,Q,I=int(d['plus']),int(d['minus']),int(d['I'])
    sym=tr[(A,c)][0]
    degA=int(A,16).bit_length()-1
    if sym in '+-':
        n['f']+=1; s=1 if sym=='+' else -1
        want_eps=s*(-1)**m
        if (want_eps==1 and Q>0) or (want_eps==-1 and P>0) or P+Q==0: ex+=1
        if (-1)**degA*s*(-1)**m==1:
            i0cells+=1
            if I>0: I0bad+=1
    elif sym=='x':
        n['x']+=1
        if P==0 or Q==0: mixbad+=1
    else:
        n['.']+=1
        if P+Q>0: dotbad+=1
print('cells',n,'A1 exceptions',ex,'A2 cells',i0cells,'with irreducibles',I0bad,'A3 not-mixed',mixbad,'A4 violations',dotbad)
