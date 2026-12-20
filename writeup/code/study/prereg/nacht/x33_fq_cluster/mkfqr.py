s=open('fqk.c').read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a,s.count(a))
    s=s.replace(a,b)
rep("static double *Kx,*H4r; static long double *Ktot; static u32 *mule; static u64 mcount;",
    "static double *Kx,*H4r; static long double *Ktot; static u32 *mule; static u64 mcount;\nstatic double *esym,*epsE,*Rrow; static u32 *T3g;")
rep("  u64 nhi=M>Qh?M/Qh:1, lim=M>Qh?Qh:M;",
    "  for(u64 x=0;x<M;x++) epsE[x]=esym[mule[x]];\n  u64 nhi=M>Qh?M/Qh:1, lim=M>Qh?Qh:M;")
rep("u64 h1=g/Qh,l1=g%Qh; const uint16_t *rowa=addT+l1*Qh,*rows=subT+l1*Qh; double acc=0;",
    "u64 h1=g/Qh,l1=g%Qh; const uint16_t *rowa=addT+l1*Qh,*rows=subT+l1*Qh; double acc=0,acce=0;")
rep("const double *A2=Ae+hi2*Qh,*Bs=Be+sh,*Bd=Be+dh;\n      double a=0; double *Ks=Kx+sh; for(u64 lo=0;lo<lim;lo++){ double t=A2[lo]*Bs[rowa[lo]]*Bd[rows[lo]]; a+=t; Ks[rowa[lo]]+=a1*t; } acc+=a; }",
    "const double *A2=Ae+hi2*Qh,*Bs=Be+sh,*Bd=Be+dh,*E2=epsE+hi2*Qh,*Es=epsE+sh,*Ed=epsE+dh;\n      double a=0,ae=0; double *Ks=Kx+sh; for(u64 lo=0;lo<lim;lo++){ u64 ra=rowa[lo],rs=rows[lo]; double t=A2[lo]*Bs[ra]*Bd[rs]; a+=t; ae+=t*(2*E2[lo]+Es[ra]+Ed[rs]); Ks[ra]+=a1*t; } acc+=a; acce+=ae; }")
rep("    H4r[mule[g]]+=(double)(We*a1*acc);",
    "    H4r[mule[g]]+=(double)(We*a1*acc); Rrow[mule[g]]+=(double)(We*a1*acce);")
rep("if(ind[th*Qh+tl]){ int j=degidx(gh*Qh+gl); T3cls[j]+=1; T3tot+=1; }",
    "if(ind[th*Qh+tl]){ int j=degidx(gh*Qh+gl); T3cls[j]+=1; T3tot+=1; T3g[gh*Qh+gl]++; }")
rep("  long double T3cls[40]={0}; long double T3tot=0;",
    "  long double T3cls[40]={0}; long double T3tot=0; T3g=calloc(N,4);")
rep("    Kx=calloc(N,8); H4r=calloc(N,8); Ktot=calloc(N,sizeof(long double)); mule=malloc(N*4);",
    """    Kx=calloc(N,8); H4r=calloc(N,8); Ktot=calloc(N,sizeof(long double)); mule=malloc(N*4);
    esym=calloc(N,8); epsE=calloc(N,8); Rrow=calloc(N,8);
    { double *eps0=malloc(N*8); eps0[0]=0; for(u64 g=1;g<N;g++){ long double S=S0*sP[g]; eps0[g]=(double)((A[g]-base*S)/(base*S)); }
      int dg[40]; for(u64 x=1;x<N;x++){ digits_of(x,n,dg); double es=0; for(int c=1;c<q;c++){ u64 y=0; for(int k=0;k<n;k++) y+=(u64)((dg[k]*c)%q)*pw[k]; es+=eps0[y]; } esym[x]=es; } free(eps0); }""")
rep("    for(int j=0;j<n;j++){ long double Hj=rho4N*C4*H4cls[j];",
    """    { long double f=rho4N*C4; long double cls[40]={0},clsH[40]={0},blk[64]={0},tot=0,sR=0,sA2=0,sq=0; int dg[40];
      FILE *fo=NULL; if(argc>4) fo=fopen(argv[4],"w");
      for(u64 g=1;g<N;g++){ u64 t=g; while(t>=(u64)q) t/=q; if(t!=1) continue; digits_of(g,n,dg);
        long double ndg=0,a2=0; for(int c=1;c<q;c++){ u64 y=0; for(int k=0;k<n;k++) y+=(u64)((dg[k]*c)%q)*pw[k]; ndg+=(long double)A[y]*A[y]-A[y]-2.0L*T3g[y]; a2+=(long double)A[y]*A[y]; }
        long double hl=f*(q-1)*H4r[g], lin=f*(2*esym[g]*H4r[g]+Rrow[g]); long double rho=ndg-hl-lin; int j=degidx(g);
        cls[j]+=rho; clsH[j]+=hl; tot+=rho; sR+=Rrow[g]; sA2+=a2; sq+=rho*rho; u64 hsh=(g*0x9E3779B97F4A7C15ull)>>58; blk[hsh]+=rho;
        if(fo) fprintf(fo,"%llu %d %.8g %.8g %.8g %.8g %.8g\\n",(unsigned long long)g,j,(double)(S0*sP[g]),(double)A[g],(double)rho,(double)hl,(double)lin); }
      if(fo) fclose(fo);
      long double mb=tot/64,vb=0; for(int k=0;k<64;k++) vb+=(blk[k]-mb)*(blk[k]-mb);
      printf("rows r_K_rows %.6Lf sd_blk %.6Lf sd_gauss %.6Lf sd_rms %.6Lf sumR %.12Lg\\n",(long double)N*tot/HL4,(long double)N*sqrtl(vb*64.0L/63.0L)/HL4,(long double)N*2*sqrtl(sA2)/HL4,(long double)N*sqrtl(sq)/HL4,sR);
      for(int j=0;j<n;j++) printf("rowcls %d Hfrac %.6Lf rK_contrib %.6Lf rK_local %.5Lf\\n",j,clsH[j]/HL4,(long double)N*cls[j]/HL4,(long double)N*cls[j]/clsH[j]);
      printf("blk"); for(int k=0;k<64;k++) printf(" %.4Lf",(long double)N*blk[k]/HL4); printf("\\n"); }
    for(int j=0;j<n;j++){ long double Hj=rho4N*C4*H4cls[j];""")
open('fqr.c','w').write(s)
