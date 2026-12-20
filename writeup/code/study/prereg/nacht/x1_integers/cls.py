import math,sys
def rdc(f):
    d={};c={}
    for l in open(f):
        a=l.split()
        if a[0]=='class': c[int(a[1])]=list(map(float,a[2:]))
        elif len(a)==2:
            try: d[a[0]]=float(a[1])
            except: pass
    return d,c
def run(pe,ph,label):
    e,ce=rdc(pe); h,ch=rdc(ph)
    out=[]
    for c in range(4):
        E2,Dg,S2W=ce[c]; d4,se,n3,w1,n=ch[c]
        res=E2-Dg-n3-d4
        out.append((res/w1,se/w1,res/Dg))
    tot_res=sum(ce[c][0]-ce[c][1]-ch[c][2]-ch[c][0] for c in range(4)); tot_w1=sum(ch[c][3] for c in range(4))
    print(label," ".join(f"c{c}={v[0]:.3f}+-{v[1]:.3f}(r/D={v[2]:.4f})" for c,v in enumerate(out)), f"all={tot_res/tot_w1:.3f}")
    return out
if __name__=='__main__':
    for k in sys.argv[1:]:
        run(f"trainc/e{k}.txt",f"trainc/h{k}.txt",k)
