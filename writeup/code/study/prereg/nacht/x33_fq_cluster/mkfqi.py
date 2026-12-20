s=open('fqh.c').read()
a=s.index("  for(u64 g=1;g<M;g++){ double a1=Ae[g]; if(a1==0.0) continue; u64 t=g; while(t>=(u64)q) t/=q; if(t!=1) continue;")
b=s.index("  for(u64 x=0;x<M;x++){ Ktot[mule[x]]+=We*Kx[x]; Kx[x]=0; }")
new='''  for(u64 h1=0;h1<nhi;h1++){
    if(h1!=0){ u64 t=h1; while(t>=(u64)q) t/=q; if(t!=1) continue; }
    for(u64 l1=0;l1<lim;l1++) accg[l1]=0;
    for(u64 hi2=0;hi2<nhi;hi2++){ int w=1; if(nhi>1&&hi2!=0){ u64 tt=hi2; while(tt>=(u64)q) tt/=q; if(tt>(u64)(q-1)/2) continue; w=2; }
      u64 sh=(u64)addT[h1*Qh+hi2]*Qh, dh=(u64)subT[h1*Qh+hi2]*Qh; const double *A2=Ae+hi2*Qh,*Bs=Be+sh,*Bd=Be+dh; double *Ks=Kx+sh,*Kd=Kx+dh;
      for(u64 l1=0;l1<lim;l1++){ u64 g=h1*Qh+l1; if(g==0) continue; double a1=Ae[g]; if(a1==0.0) continue;
        if(h1==0){ u64 t=l1; while(t>=(u64)q) t/=q; if(t!=1) continue; }
        const uint16_t *rowa=addT+l1*Qh,*rows=subT+l1*Qh; double a=0;
        if(w==1){ for(u64 lo=0;lo<lim;lo++){ double t=A2[lo]*Bs[rowa[lo]]*Bd[rows[lo]]; a+=t; Ks[rowa[lo]]+=a1*t; } accg[l1]+=a; }
        else { for(u64 lo=0;lo<lim;lo++){ double t=A2[lo]*Bs[rowa[lo]]*Bd[rows[lo]]; a+=t; double at=a1*t; Ks[rowa[lo]]+=at; Kd[rows[lo]]+=at; } accg[l1]+=2*a; } } }
    for(u64 l1=0;l1<lim;l1++){ u64 g=h1*Qh+l1; if(g==0) continue; double a1=Ae[g]; if(a1==0.0) continue;
      if(h1==0){ u64 t=l1; while(t>=(u64)q) t/=q; if(t!=1) continue; }
      double acc=accg[l1]; H4r[mule[g]]+=(double)(We*a1*acc);
      long double v=We*(long double)(q-1)*a1*acc; HL4sum+=v; H4cls[de+degidx(g)]+=v; } }
'''
s=s[:a]+new+s[b:]
assert s.count("static double *Kx,*H4r;")==1
s=s.replace("static double *Kx,*H4r;","static double accg[70000]; static double *Kx,*H4r;")
open('fqi.c','w').write(s)
