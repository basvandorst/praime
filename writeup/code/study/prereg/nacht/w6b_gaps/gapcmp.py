import sys, math
def parse(f):
    D={}
    for l in open(f):
        a=l.split()
        if not a: continue
        if a[0]=='hist': D['hist']={int(x.split(':')[0]):float(x.split(':')[1]) for x in a[1:]}
        elif a[0] in('t2','t4','t8','tq'): D[a[0]]=[float(x) for x in a[1:]]
        elif a[0]=='gaps': D['ng']=int(a[1]); D['maxg']=int(a[3])
        elif a[0]=='gapsum': D['s1']=float(a[1]);D['s2']=float(a[3]);D['l1']=float(a[5]);D['l2']=float(a[7])
        elif a[0]=='ngap': D['ng']=float(a[1]);D['s1']=float(a[3]);D['s2']=float(a[5]);D['l1']=float(a[7]);D['l2']=float(a[9]) if len(a)>9 else 0
        elif a[0]=='n' and 'p' in a: D['p']=float(a[7])
    return D
def corr(D):
    ng=D['ng'];m=D['s1']/ng;v=D['s2']/ng-m*m
    return (D['l1']/(ng-1)-m*m)/v, v
def corr2(D):
    ng=D['ng'];m=D['s1']/ng;v=D['s2']/ng-m*m
    return (D['l2']/(ng-2)-m*m)/v
def tail(h,G): return sum(v for g,v in h.items() if g>=G)
def bins(h,edges):
    out=[]
    for i in range(len(edges)-1):
        out.append(sum(v for g,v in h.items() if edges[i]<=g<edges[i+1]))
    return out
def chi(obs,pred,edges):
    o=bins(obs,edges);e=bins(pred,edges)
    c=sum((x-y)**2/y for x,y in zip(o,e) if y>0)
    return c,len(o)
if __name__=='__main__':
    data=parse(sys.argv[1])
    cd,vd=corr(data)
    print('data var %.2f corr1 %.5f maxg %d'%(vd,cd,data['maxg']))
    edges=list(range(2,60,2))+list(range(60,200,10))+[200,260,350,100000]
    for mf in sys.argv[2:]:
        M=parse(mf); cm,vm=corr(M)
        c,k=chi(data['hist'],M['hist'],edges)
        sm=sum(M['hist'].values()); sd=sum(data['hist'].values())
        Mh={g:v*sd/sm for g,v in M['hist'].items()}
        G=data['maxg']
        print(mf,'var %.2f corr1 %.5f chi2 %.1f/%d  E#gaps>=maxg %.3f  E#>=maxg+1 %.3f'%(vm,cm,c,k-1,tail(Mh,G),tail(Mh,G+2)))
