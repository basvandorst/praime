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
  const double S0=3.3315135397083746;
  long double sA=0,sS=0,sSA=0,sS2=0,sE2=0,sE=0; u64 nadm=0;
  long double sAA=0,sS3=0,sS2A=0,sS4=0,sS3A=0;
  for(u64 h=1;h<N;h++){
    double Sh=(double)S[h]*S0;
    double A=base+D[h];
    double E=D[h]-(Sh-1.0)*base;
    if(S[h]!=0.0){ nadm++; sE2+=(long double)E*E; sE+=E; }
    sA+=A; sAA+=(long double)A*A; sS+=Sh; sSA+=(long double)Sh*A; sS2+=(long double)Sh*Sh;
    sS3+=(long double)Sh*Sh*Sh; sS2A+=(long double)Sh*Sh*A; sS4+=(long double)Sh*Sh*Sh*Sh; sS3A+=(long double)Sh*Sh*Sh*A;
  }
  printf("n %d  I %llu  base %.4f  admissible shifts %llu\n",n,(unsigned long long)I,base,(unsigned long long)nadm);
  printf("  check  sum_h A = %.1Lf   I(I-1) = %.1f   diff %.3Lf\n", sA, (double)I*(I-1), sA-(long double)I*(I-1));
  printf("  sum rule  sum_h E = %+.4Lf = %+.5Lf base\n", sE, sE/base);
  printf("  kappa (all admissible h) = %.5Lf     mean E = %+.5Lf\n", sE2/nadm/base, sE/nadm);
  printf("  sum_h S = %.4Lf   (2^n - n - 2 = %.4f)\n", sS, (double)N-n-2);
  printf("  sum_h S^2 = %.4Lf = %.10Lf * 2^n\n", sS2, sS2/(long double)N);
  printf("  sum_h S*A = %.4Lf ; base*sum_h S^2 = %.4Lf ; ratio %.6Lf\n", sSA, base*sS2, sSA/(base*sS2));
  {
    int NB=8192; double *kv=calloc(NB,sizeof(double)),*kc=calloc(NB,sizeof(double)),*ks=calloc(NB,sizeof(double));
    for(u64 h=1;h<N;h++){
      if(S[h]==0.0) continue;
      double Sh=S[h]*S0, E=D[h]-(Sh-1.0)*base;
      int j=(int)(Sh*100.0+0.5); if(j>=NB) j=NB-1;
      kv[j]+=E*E/base; kc[j]+=1; ks[j]+=Sh;
    }
    printf("  Var(E)/base per singular-series class:\n");
    for(int pass=0;pass<6;pass++){
      int bi=-1; double bc=-1;
      for(int t=0;t<NB;t++) if(kc[t]>bc){ bc=kc[t]; bi=t; }
      if(bi<0||bc<=0) break;
      double Sm=ks[bi]/kc[bi], v=kv[bi]/kc[bi];
      printf("    S = %.4f  shifts %10.0f  Var/base = %.4f  lambda = %.4f  n(1-lambda) = %.3f\n",
        Sm, bc, v, v/Sm, (double)n*(1.0-v/Sm));
      kc[bi]=-1;
    }
  }
  printf("INGREDIENTS n=%d I=%llu base=%.12e nadm=%llu sumA=%.14Le sumA2=%.14Le sumSA=%.14Le sumS2=%.14Le kappa=%.10Lf\n",
     n,(unsigned long long)I,base,(unsigned long long)nadm,sA,sAA,sSA,sS2,sE2/nadm/base);
  printf("  j=1: (sum S A - base sum S^2)/(base <S^2>) = %.5Lf   [2^n = %llu]\n",
     (sSA-base*sS2)/(base*sS2/(long double)N), (unsigned long long)N);
  printf("  j=2: (sum S^2 A - base sum S^3)/(base <S^3>) = %.5Lf\n",
     (sS2A-base*sS3)/(base*sS3/(long double)N));
  printf("  j=3: (sum S^3 A - base sum S^4)/(base <S^4>) = %.5Lf\n",
     (sS3A-base*sS4)/(base*sS4/(long double)N));
  printf("  sum_h A^2 / (2^n base^2) = %.6Lf ; 2 I(I-1)/(2^n base^2) = %.6Lf\n",
     sAA/((long double)N*base*base), 2.0L*I*(I-1)/((long double)N*base*base));
  printf("KSR n=%d I=%llu sumSA=%.21Le sumS2=%.21Le kappa_sr=%.10Lf\n",n,(unsigned long long)I,sSA,sS2,(long double)N*(sSA/((long double)I*(long double)I/(long double)N*sS2)-1.0L));
  return 0;
}
