#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irrlist[33]; static u64 nirr[33];
static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }
static int divides(u64 g,u64 f){ int dg=degree(g); while(f&&degree(f)>=dg) f^=g<<(degree(f)-dg); return f==0; }
static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d; u64 nw=(d>=6)?(cap>>6):1;
    u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
    u64 mask=cap-1;
    for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
      u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask; u64 cnt=1ull<<k;
      for(u64 sx=0;sx<cnt;sx++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(sx+1<cnt){ int j=__builtin_ctzll(sx+1); idx^=(gb<<j)&mask; } }
    }
    u64 c=0; for(u64 i=0;i<nw;i++) c+=__builtin_popcountll(bs[i]);
    irrlist[d]=malloc((c?c:1)*sizeof(u64)); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
}

static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }
int main(int argc,char**argv){
  int n=atoi(argv[1]);
  int mg=n-2;
  u64 G=1ull<<mg;
  build_small(n-3);
  double *R=malloc(G*sizeof(double));
  for(u64 g=0;g<G;g++) R[g]=1.0;
  for(int d=2; d<=n-3 && d<mg; d++){
    double fac=((double)(1ull<<d)-1.0)/((double)(1ull<<d)-2.0);
    u64 lim=1ull<<(mg-d);
    for(u64 i=0;i<nirr[d];i++){
      u64 P=irrlist[d][i];
      for(u64 m=1; m<lim; m++){ u64 g=clmul(P,m); if(g<G) R[g]*=fac; }
    }
  }
  long double tot=0;
  for(u64 g=1;g<G;g++) tot+=R[g];
  long double S0=3.3315135397L;
  long double SS=S0*tot;
  long long I=0;
  { long long s=0; for(int d=1;d<=n;d++) if(n%d==0){ int mu=1,m=d,p=2,ok=1;
      while((long)p*p<=m){ if(m%p==0){ m/=p; if(m%p==0){ok=0;break;} mu=-mu; } p++; }
      if(!ok) continue; if(m>1) mu=-mu; s+=(long long)mu*(1ll<<(n/d)); }
    I=s/n; }
  long double base=(long double)I*I/(long double)(1ull<<n);
  long double lhs=(long double)I*(I-1);
  long double rhs=base*SS;
  printf("n %2d  I %lld  shifts %llu  sum S = %.4Lf  I(I-1) = %.4Lf  base*sumS = %.4Lf\n",
     n,I,(unsigned long long)(G-1),SS,lhs,rhs);
  printf("      total error = %.4Lf = %.5Lf * base = %+.5Lf per shift in units of sqrt(base) : %+.5Lf\n",
     lhs-rhs,(lhs-rhs)/base,(lhs-rhs)/(G-1),(lhs-rhs)/(G-1)/sqrtl(base));
  return 0;
}
