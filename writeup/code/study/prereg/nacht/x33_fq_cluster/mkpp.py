s=open('fqk.c').read()
a=s.index("  long double E4=0,E4g=0,sAall=0;")
head=s[:a]
# drop goldbach second transform to save time is not needed; keep as is up to A and r
tail='''  long double base=(long double)I*I/N; long double sAll=0,sS=0; for(u64 g=1;g<N;g++){ sAll+=A[g]; sS+=S0*sP[g]; }
  printf("q %d n %d N %llu I %llu Imob %.1Lf sumA_nonzero-I(I-1) %.0Lf sumS %.6Lf pred %.6Lf (I-base*n)/base %.6Lf\\n",q,n,(unsigned long long)N,(unsigned long long)I,Imob,sAll-(long double)I*(I-1),sS,(long double)N-n-(long double)q/(q-1),((long double)I-base*n)/base);
  int dg[40];
  for(int a0=0;a0<2;a0++){ long double cl[64]={0}; for(u64 g=1;g<N;g++){ digits_of(g,n,dg); int v=0; for(int k=n-1;k>=0;k--) v=(v*a0+dg[k])%q; cl[v]+=A[g]-base*S0*sP[g]; }
    printf("classsum prime t-%d:",a0); for(int c=0;c<q;c++) printf(" %.6Lf",cl[c]/base); printf("\\n"); }
  { long double wE[64]={0},wH[64]={0}; u64 wc[64]={0}; for(u64 g=1;g<N;g++){ digits_of(g,n,dg); int w=0; for(int a0=0;a0<q;a0++){ int v=0; for(int k=n-1;k>=0;k--) v=(v*a0+dg[k])%q; if(v==0) w++; } wE[w]+=A[g]-base*S0*sP[g]; wH[w]+=base*S0*sP[g]; wc[w]++; }
    for(int w=0;w<=q&&w<n;w++) if(wc[w]) printf("omega %d shifts %llu Neps %.6Lf sumE/base %.6Lf\\n",w,(unsigned long long)wc[w],(long double)N*wE[w]/wH[w],wE[w]/base); }
  return 0; }
'''
open('pairpat.c','w').write(head+tail)
