#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
typedef int32_t i32;
static u64 *irrlist[33]; static u64 nirr[33];
static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }
static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }
static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
    u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
    for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
      u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
    u64 c=0; for(u64 i=0;i<nw;i++) c+=__builtin_popcountll(bs[i]);
    irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
}
int main(int argc,char**argv){
  int n=atoi(argv[1]);
  u64 N=1ull<<n, mask=N-1;
  build_small(n-3<1?1:n-3);
  i32 *F=malloc(N*sizeof(i32));
  for(u64 i=0;i<N;i++) F[i]=1;
  for(int d=1; d<=n/2; d++){ int k=n-d;
    for(u64 a=0;a<nirr[d];a++){ u64 gb=irrlist[d][a], idx=(gb<<k)&mask, cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ F[idx]=0; if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } } }
  u64 I=0; for(u64 i=0;i<N;i++) I+=F[i];
  for(u64 len=1; len<N; len<<=1) for(u64 i=0;i<N;i+=len<<1) for(u64 j=i;j<i+len;j++){ i32 x=F[j],y=F[j+len]; F[j]=x+y; F[j+len]=x-y; }
  double *D=malloc(N*sizeof(double));
  for(u64 a=0;a<N;a++){ double v=F[a]; D[a]=v*v; }
  D[0]=0;
  free(F);
  for(u64 len=1; len<N; len<<=1) for(u64 i=0;i<N;i+=len<<1) for(u64 j=i;j<i+len;j++){ double x=D[j],y=D[j+len]; D[j]=x+y; D[j+len]=x-y; }
  double base=(double)I*(double)I/(double)N;
  for(u64 h=0;h<N;h++) D[h]/= (double)N;
  double *S=malloc(N*sizeof(double));
  u64 tt=0b110;
  for(u64 h=0;h<N;h++) S[h]=0.0;
  for(u64 g=0; g<(N>>2); g++){ u64 h=clmul(tt,g); if(h<N) S[h]=1.0; }
  for(int d=2; d<=n-1; d++){
    double fac=((double)(1ull<<d)-1.0)/((double)(1ull<<d)-2.0);
    u64 lim=(d<n)?(1ull<<(n-d)):0;
    for(u64 i=0;i<nirr[d];i++){ u64 P=irrlist[d][i];
      for(u64 m=1;m<lim;m++){ u64 h=clmul(P,m); if(h<N && S[h]!=0.0) S[h]*=fac; } }
  }
  const double S0=3.3315135397;
  {
    double C0=(double)I-(double)I*I/(double)N;
    double *V=malloc(N*sizeof(double));
    V[0]=0.0;
    long double chk=0;
    for(u64 h=1;h<N;h++){ double Sh=S[h]*S0; V[h]=D[h]-(Sh-1.0)*base; chk+=(long double)V[h]*V[h]; }
    (void)C0;
    u64 nadm0=0; for(u64 h=1;h<N;h++) if(S[h]!=0.0) nadm0++;
    printf("  kappa from the h-domain  = %.5Lf\n", chk/nadm0/base);
    for(u64 len=1; len<N; len<<=1) for(u64 i=0;i<N;i+=len<<1) for(u64 j=i;j<i+len;j++){ double x=V[j],y=V[j+len]; V[j]=x+y; V[j+len]=x-y; }
    long double tot=0; for(u64 a=0;a<N;a++) tot+=(long double)V[a]*V[a];
    printf("  parseval check: (1/2^n) sum rho^2 = %.5Lf  (should match)\n", tot/(long double)N/nadm0/base);
    double thr=3.0*sqrt((double)I);
    long double pk=0,bg=0; u64 npk=0;
    for(u64 a=0;a<N;a++){
      double uu=sqrt(fabs(D[0]));(void)uu;
      if(fabs(V[a])>0 && 0) {}
    }
    long double big=0; u64 nbig=0;
    for(u64 a=0;a<N;a++){ long double r=(long double)V[a]*V[a];
      if(fabsl((long double)V[a]) > 40.0L*(long double)I*sqrtl((long double)I)/(long double)N*(long double)N/(long double)I){ }
      tot=tot; (void)r; }
    (void)pk;(void)bg;(void)npk;(void)big;(void)nbig;(void)thr;
    long double srt[1]; (void)srt;
    {
      u64 K=24; printf("  largest residual frequencies rho(a)/(I sqrt(I)):\n");
      unsigned char *used=calloc(N,1);
      for(u64 t=0;t<K;t++){
        u64 best=0; long double bv=-1;
        for(u64 a=0;a<N;a++){ if(used[a]) continue; long double v=fabsl((long double)V[a]); if(v>bv){bv=v;best=a;} }
        used[best]=1;
        if(t<8) printf("    a=%-10llu rho = %+.4Le   rho/(I^1.5) = %+.5Lf\n",(unsigned long long)best,(long double)V[best],
           (long double)V[best]/((long double)I*sqrtl((long double)I)));
      }
      long double sel=0; u64 nsel=0;
      for(u64 a=0;a<N;a++) if(used[a]){ sel+=(long double)V[a]*V[a]; nsel++; }
      printf("    those %llu frequencies carry %.4Lf of the %llu-shift variance (kappa units %.5Lf)\n",
        (unsigned long long)nsel, sel/tot, (unsigned long long)nadm0, sel/(long double)N/nadm0/base);
      free(used);
    }
    free(V);
  }

  long double sA=0,sS=0,sSA=0,sS2=0,sE2=0,sE=0; u64 nadm=0;
  long double sAA=0;
  for(u64 h=1;h<N;h++){
    double Sh=(double)S[h]*S0;
    double A=base+D[h];
    double E=D[h]-(Sh-1.0)*base;
    if(S[h]!=0.0){ nadm++; sE2+=(long double)E*E; sE+=E; }
    sA+=A; sAA+=(long double)A*A; sS+=Sh; sSA+=(long double)Sh*A; sS2+=(long double)Sh*Sh;
  }
  printf("n %d  I %llu  base %.4f  admissible shifts %llu\n",n,(unsigned long long)I,base,(unsigned long long)nadm);
  printf("  check  sum_h A = %.1Lf   I(I-1) = %.1f   diff %.3Lf\n", sA, (double)I*(I-1), sA-(long double)I*(I-1));
  printf("  sum rule  sum_h E = %+.4Lf = %+.5Lf base\n", sE, sE/base);
  printf("  kappa (all admissible h) = %.5Lf     mean E = %+.5Lf\n", sE2/nadm/base, sE/nadm);
  printf("  sum_h S = %.4Lf   (2^n - n - 2 = %.4f)\n", sS, (double)N-n-2);
  printf("  sum_h S^2 = %.4Lf = %.5Lf * 2^n\n", sS2, sS2/(long double)N);
  printf("  sum_h S*A = %.4Lf ; base*sum_h S^2 = %.4Lf ; ratio %.6Lf\n", sSA, base*sS2, sSA/(base*sS2));
  {
    int NB=600; double *ks=calloc(NB,sizeof(double)),*kv=calloc(NB,sizeof(double)),*kc=calloc(NB,sizeof(double));
    int nb2=0;
    for(u64 h=1;h<N;h++){
      if(S[h]==0.0) continue;
      double Sh=S[h]*S0, E=D[h]-(Sh-1.0)*base;
      double key=floor(Sh*100.0+0.5)/100.0;
      int j=-1; for(int t=0;t<nb2;t++) if(ks[t]==key){ j=t; break; }
      if(j<0){ if(nb2>=NB) continue; j=nb2++; ks[j]=key; }
      kv[j]+=E*E/base; kc[j]+=1;
    }
    for(int t=0;t<nb2;t++){ int bi=t; for(int u=t+1;u<nb2;u++) if(kc[u]>kc[bi]) bi=u;
      double z; z=ks[t];ks[t]=ks[bi];ks[bi]=z; z=kv[t];kv[t]=kv[bi];kv[bi]=z; z=kc[t];kc[t]=kc[bi];kc[bi]=z; }
    printf("  Var(E)/base per singular-series class (S rounded to 0.01):\n");
    double sw=0,sx=0,sy=0,sxx=0,sxy=0;
    for(int t=0;t<nb2;t++){
      if(kc[t]<2000) continue;
      double v=kv[t]/kc[t];
      if(t<9) printf("    S = %.2f  shifts %10.0f  Var/base = %.4f   ratio to S: %.4f\n", ks[t], kc[t], v, v/ks[t]);
      sw+=kc[t]; sx+=kc[t]*ks[t]; sy+=kc[t]*v; sxx+=kc[t]*ks[t]*ks[t]; sxy+=kc[t]*ks[t]*v;
    }
    double bb=(sw*sxy-sx*sy)/(sw*sxx-sx*sx), aa=(sy-bb*sx)/sw;
    printf("    weighted fit  Var/base = %.4f + %.4f * S   (classes with >=2000 shifts)\n", aa, bb);
  }
  printf("  sum_h A^2 / (2^n base^2) = %.6Lf ; 2 I(I-1)/(2^n base^2) = %.6Lf\n",
     sAA/((long double)N*base*base), 2.0L*I*(I-1)/((long double)N*base*base));
  return 0;
}
