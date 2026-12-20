#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <quadmath.h>
typedef uint64_t u64;
typedef uint32_t u32;
typedef __float128 f128;

static const f128 S0Q = 3.3315135397083746270915341217767805Q;
static u64 *irrlist[40]; static u64 nirr[40];

static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }

static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}

static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d;
    u64 *bs=sieve_bits(d);
    u64 c=0; for(u64 low=0; low<cap; low++) c+=(bs[low>>6]>>(low&63))&1;
    irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
}

static void fwht(double *a,u64 len){
  for(u64 h=1; h<len; h<<=1) for(u64 i=0;i<len;i+=h<<1) for(u64 j=i;j<i+h;j++){ double x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; }
}

static int n,m; static u64 Ival; static u32 *A;
static u64 *plist; static int *pdeg; static u64 np;
static f128 totw, Xsum;
static f128 dW[40], dWV[40], dWVd[40], dRat[40], dRat2[40], pRat[40], pRat2[40], dWB[40];
static u64 dCnt[40], dCntR[40], pCnt[40];
static FILE *small;
static double *Sarr; static f128 basew; static f128 dHL[40], dHLd[40];
static u64 nmod, chk, sumB; static FILE *samp;

static void visit(u64 d,int dd,f128 w,u64 phi,f128 gsum,int nf){
  u64 B=0;
  int kmax=m-1-dd;
  u64 cnt=1ull<<(kmax+1), g=d;
  long double BS=0;
  for(u64 s=1;s<cnt;s++){ B+=A[g]; BS+=Sarr[g]; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=d<<j; } }
  nmod++; chk+=B*(d*0x9E3779B97F4A7C15ull); sumB+=B;
  if(samp && (d*0x9E3779B97F4A7C15ull)%40000ull==7ull) fprintf(samp,"%llu %d %llu\n",(unsigned long long)d,dd,(unsigned long long)B);
  totw+=w*(f128)B;
  __int128 num=((__int128)(B+Ival))*(__int128)phi-(__int128)Ival*(__int128)Ival;
  f128 V=(f128)num/(f128)phi;
  f128 g_=gsum-2.0Q+2.0Q/(f128)phi;
  f128 Vd=g_*((f128)(1ull<<n))/((f128)n*(f128)n);
  f128 VHL=basew*S0Q*(f128)BS+(f128)Ival-(f128)Ival*(f128)Ival/(f128)phi;
  dHL[dd]+=w*(V-VHL); dHLd[dd]+=w*(VHL-Vd);
  dW[dd]+=w; dWV[dd]+=w*V; dWVd[dd]+=w*Vd; dWB[dd]+=w*(f128)B; dCnt[dd]++;
  if(g_>0.5Q){ f128 r=V/Vd; dRat[dd]+=r; dRat2[dd]+=r*r; dCntR[dd]++; if(nf==1){ pRat[dd]+=r; pRat2[dd]+=r*r; pCnt[dd]++; } }
  if(dd<=9 && small) fprintf(small,"%llu %d %d %llu %llu %.12e %.12e\n",(unsigned long long)d,dd,nf,(unsigned long long)phi,(unsigned long long)B,(double)V,(double)Vd);
}

static void rec(u64 start,u64 d,int dd,f128 w,u64 phi,f128 gsum,int nf){
  visit(d,dd,w,phi,gsum,nf);
  for(u64 i=start;i<np;i++){
    int e=pdeg[i];
    if(dd+e>m-1) break;
    u64 q=1ull<<e;
    rec(i+1,clmul(d,plist[i]),dd+e,w/(f128)(q-2),phi*(q-1),gsum+(f128)e*(f128)(q-2)/(f128)(q-1),nf+1);
  }
}

static void pq(const char *lab,f128 x){ char buf[80]; quadmath_snprintf(buf,sizeof buf,"%.30Qe",x); printf("%s %s\n",lab,buf); }

int main(int argc,char**argv){
  n=atoi(argv[1]); m=n-2;
  const char *mode=argc>2?argv[2]:"sv";
  u64 N=1ull<<n, M2=1ull<<m, mask=N-1;
  int maxd=m-1; if(n/2>maxd) maxd=n/2;
  build_small(maxd);
  u64 *bits=sieve_bits(n);
  double *D=malloc(M2*sizeof(double));
  Ival=0;
  for(u64 u=0;u<M2;u++){ u64 f=(3ull^(u<<1)^(u<<2))&mask; int b=(bits[f>>6]>>(f&63))&1; D[u]=b; Ival+=b; }
  free(bits);
  fwht(D,M2);
  for(u64 u=0;u<M2;u++) D[u]=D[u]*D[u];
  fwht(D,M2);
  A=malloc(M2*sizeof(u32));
  u64 sumA=0; int bad=0;
  for(u64 g=0;g<M2;g++){ double v=D[g]/(double)M2; u64 a=(u64)(v+0.5); if((double)a!=v) bad++; A[g]=(u32)a; if(g) sumA+=a; }
  A[0]=0;
  free(D);
  printf("n %d m %d I %llu  sum_{g!=0} A = %llu  I(I-1) = %llu  nonint %d\n",n,m,(unsigned long long)Ival,(unsigned long long)sumA,(unsigned long long)(Ival*(Ival-1)),bad);
  f128 Iq=(f128)Ival, base=Iq*Iq/(f128)N;
  {
    f128 *x=calloc(m+1,sizeof(f128)); x[0]=1.0Q;
    for(int e=2;e<=m-1;e++){ u64 q=1ull<<e; f128 ep=(f128)(2*q-3)/((f128)(q-2)*(f128)(q-2));
      for(u64 i=0;i<nirr[e];i++) for(int k=m-1;k>=e;k--) x[k]+=ep*x[k-e]; }
    Xsum=0; for(int k=0;k<=m-1;k++) Xsum+=x[k]*(f128)((1ull<<(m-k))-1);
    free(x);
  }
  pq("sumS2_exactDP",S0Q*S0Q*Xsum);
  if(strchr(mode,'s')){
    double *S=malloc(M2*sizeof(double));
    for(u64 g=0;g<M2;g++) S[g]=1.0;
    S[0]=0.0;
    for(int e=2;e<=m-1;e++){
      double fac=((double)(1ull<<e)-1.0)/((double)(1ull<<e)-2.0);
      int kmax=m-1-e; u64 cnt=1ull<<(kmax+1);
      for(u64 i=0;i<nirr[e];i++){ u64 P=irrlist[e][i], g=P;
        for(u64 s=1;s<cnt;s++){ S[g]*=fac; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=P<<j; } } }
    }
    long double S0l=3.3315135397083746270915341217767805L;
    long double sSA=0,sS2=0,sS=0;
    for(u64 g=1;g<M2;g++){ long double Sh=(long double)S[g]*S0l; sSA+=Sh*(long double)A[g]; sS2+=Sh*Sh; sS+=Sh; }
    Sarr=S;
    long double bl=(long double)Ival*(long double)Ival/(long double)N;
    printf("SROUTE n=%d sumS=%.6Lf (2^n-n-2=%llu) sumSA=%.21Le sumS2=%.21Le\n",n,sS,(unsigned long long)(N-n-2),sSA,sS2);
    printf("SROUTE n=%d kappa_sr(engine sumS2)=%.10Lf\n",n,(long double)N*(sSA/(bl*sS2)-1.0L));
    f128 ks=(f128)N*((f128)sSA/(base*S0Q*S0Q*Xsum)-1.0Q);
    pq("SROUTE kappa_sr(exact sumS2)",ks);
  }
  basew=base;
  if(strchr(mode,'v')){
    np=0; for(int e=2;e<=m-1;e++) np+=nirr[e];
    plist=malloc(np*8); pdeg=malloc(np*sizeof(int));
    u64 k=0; for(int e=2;e<=m-1;e++) for(u64 i=0;i<nirr[e];i++){ plist[k]=irrlist[e][i]; pdeg[k]=e; k++; }
    char fn[64]; snprintf(fn,sizeof fn,"vsmall_%d.txt",n); small=fopen(fn,"w");
    snprintf(fn,sizeof fn,"sample_kr_%d.txt",n); samp=fopen(fn,"w");
    totw=0; nmod=0;
    rec(0,1,0,1.0Q,1,0.0Q,0);
    fclose(small); fclose(samp);
    printf("moduli %llu checksum %llu sumB %llu\n",(unsigned long long)nmod,(unsigned long long)chk,(unsigned long long)sumB);
    pq("DROUTE sum_d w_d B(d)",totw);
    pq("DROUTE sumSA = S0 sum w_d B",S0Q*totw);
    f128 kd=(f128)N*(totw/(S0Q*base*Xsum)-1.0Q);
    pq("DROUTE kappa_sr",kd);
    printf("HLDEG deg  (S0/M)sum w(V-V_HL)/base  (S0/M)sum w(V_HL-V_diag)/base\n");
    f128 cM=S0Q/4.1771187420889052762413420633282858Q/base;
    for(int dd=0;dd<=m-1;dd++) printf("HLDEG %d %.8f %.8f\n",dd,(double)(cM*dHL[dd]),(double)(cM*dHLd[dd]));
    printf("PERDEG deg count sum_w sum_wB sum_wV sum_wVdiag ratio_agg mean_r sd_r nr prime_mean_r prime_sd_r nprime\n");
    for(int dd=0;dd<=m-1;dd++){
      double mr=0,sr=0,pm=0,ps=0;
      if(dCntR[dd]){ mr=(double)(dRat[dd]/dCntR[dd]); sr=(double)(dRat2[dd]/dCntR[dd])-mr*mr; sr=sr>0?__builtin_sqrt(sr):0; }
      if(pCnt[dd]){ pm=(double)(pRat[dd]/pCnt[dd]); ps=(double)(pRat2[dd]/pCnt[dd])-pm*pm; ps=ps>0?__builtin_sqrt(ps):0; }
      char b1[60],b2[60],b3[60],b4[60];
      quadmath_snprintf(b1,60,"%.20Qe",dW[dd]); quadmath_snprintf(b2,60,"%.20Qe",dWB[dd]);
      quadmath_snprintf(b3,60,"%.20Qe",dWV[dd]); quadmath_snprintf(b4,60,"%.20Qe",dWVd[dd]);
      printf("PERDEG %d %llu %s %s %s %s %.8f %.6f %.6f %llu %.6f %.6f %llu\n",dd,(unsigned long long)dCnt[dd],b1,b2,b3,b4,
        dWVd[dd]!=0?(double)(dWV[dd]/dWVd[dd]):0.0,mr,sr,(unsigned long long)dCntR[dd],pm,ps,(unsigned long long)pCnt[dd]);
    }
  }
  return 0;
}
