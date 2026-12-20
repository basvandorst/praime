s=open('fqk.c').read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a,s.count(a))
    s=s.replace(a,b)
rep("""    for(u64 hi2=0;hi2<nhi;hi2++){ u64 sh=(u64)addT[h1*Qh+hi2]*Qh, dh=(u64)subT[h1*Qh+hi2]*Qh; const double *A2=Ae+hi2*Qh,*Bs=Be+sh,*Bd=Be+dh;
      double a=0; double *Ks=Kx+sh; for(u64 lo=0;lo<lim;lo++){ double t=A2[lo]*Bs[rowa[lo]]*Bd[rows[lo]]; a+=t; Ks[rowa[lo]]+=a1*t; } acc+=a; }""",
"""    for(u64 hi2=0;hi2<nhi;hi2++){ int w=1; if(nhi>1&&hi2!=0){ u64 tt=hi2; while(tt>=(u64)q) tt/=q; if(tt>(u64)(q-1)/2) continue; w=2; }
      u64 sh=(u64)addT[h1*Qh+hi2]*Qh, dh=(u64)subT[h1*Qh+hi2]*Qh; const double *A2=Ae+hi2*Qh,*Bs=Be+sh,*Bd=Be+dh;
      double a=0; double *Ks=Kx+sh,*Kd=Kx+dh;
      if(w==1){ for(u64 lo=0;lo<lim;lo++){ double t=A2[lo]*Bs[rowa[lo]]*Bd[rows[lo]]; a+=t; Ks[rowa[lo]]+=a1*t; } acc+=a; }
      else { for(u64 lo=0;lo<lim;lo++){ double t=A2[lo]*Bs[rowa[lo]]*Bd[rows[lo]]; a+=t; double at=a1*t; Ks[rowa[lo]]+=at; Kd[rows[lo]]+=at; } acc+=2*a; } }""")
rep("  { u32 *il=malloc((I+1)*4); u64 c=0;","  if(doHL==2){ T3tot=T3fft; } else { u32 *il=malloc((I+1)*4); u64 c=0;")
open('fqh.c','w').write(s)
