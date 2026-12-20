import math,sys
HLC=[2.64695,3.09299,3.21383,3.28020]
def rd(tf,hf,W=210):
    E2={};W1={};D={};L2={};LE={};d4={};n3={};s2w={}
    for l in open(tf):
        a=l.split()
        if a[0]=='class':c=int(a[1]);E2[c]=float(a[2]);W1[c]=float(a[3]);D[c]=float(a[4])
        elif a[0]=='lclass' and int(a[1])==W:c=int(a[2]);L2[c]=float(a[3]);LE[c]=float(a[4])
    for l in open(hf):
        a=l.split()
        if a[0]=='classex':c=int(a[1]);d4[c]=float(a[2]);n3[c]=float(a[3]);s2w[c]=float(a[4])
    r={};craw={}
    for c in range(4):
        craw[c]=(E2[c]-D[c]-n3[c]-d4[c])/(2*s2w[c])
        r[c]=craw[c]-L2[c]/W1[c]-2*(LE[c]-L2[c])/W1[c]-HLC[c]
    tot_c=sum(E2[c]-D[c]-n3[c]-d4[c] for c in range(4))/sum(2*s2w[c] for c in range(4))
    chk=max(abs(W1[c]/(2*s2w[c])-1) for c in range(4))
    return r,craw,W1,tot_c,chk
if __name__=='__main__':
    if sys.argv[1:2]==['check']:
        x=int(sys.argv[2]);r,craw,W1,tot,chk=rd(f'c3/t{x}.txt',f'c3/hl{x}.txt')
        print('check x',x,'total c_raw from classes %.4f'%tot,'W1 consistency %.1e'%chk);sys.exit()
    XS=[40000,56000,80000,112000,160000,224000,320000,448000]
    out=[]
    def P(s):
        print(s);out.append(s)
    dl=[];rt=[];rc=[[],[],[],[]]
    for x in XS:
        r,craw,W1,tot,chk=rd(f'c3/t{x}.txt',f'c3/hl{x}.txt')
        wa=W1[0]+W1[1];wb=W1[2]+W1[3]
        ra=(r[0]*W1[0]+r[1]*W1[1])/wa;rb=(r[2]*W1[2]+r[3]*W1[3])/wb
        rtot=(ra*wa+rb*wb)/(wa+wb)
        dl.append(ra-rb);rt.append(rtot)
        for c in range(4):rc[c].append(r[c])
        P('x=%d c_raw %.3f r_tot %+.3f | r by class (none, 5|h, 3|h, 15|h): %s | r(3 not| h) %+.3f r(3|h) %+.3f Delta %+.3f'%(x,tot,rtot,' '.join('%+.3f'%r[c] for c in range(4)),ra,rb,ra-rb))
    n=len(XS);md=sum(dl)/n;sd=math.sqrt(sum((v-md)**2 for v in dl)/(n-1)/n);mr=sum(rt)/n
    P('pooled: r_tot %+.3f; mean r by class %s'%(mr,' '.join('%+.3f'%(sum(v)/n) for v in rc)))
    P('pooled Delta = r(3 not| h) - r(3|h) = %+.3f +- %.3f; H_S2 (weight S^2): 0; H_S1 (weight S): 0.75 r_tot = %+.3f'%(md,sd,0.75*mr))
    P('P3 (Delta <= -0.125): '+('PASS' if md<=-0.125 else 'FAIL'))
    open('verdict_x34_3.txt','w').write('\n'.join(out)+'\n')
