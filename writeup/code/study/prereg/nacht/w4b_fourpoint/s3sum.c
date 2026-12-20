#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irr[40]; static u64 nirr[40];
static int dg(u64 a){ return 63-__builtin_clzll(a); }
static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irr[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}
static void build_small(int maxd){
  for(int d=1;d<=maxd;d++){ u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 l=0;l<cap;l++) c+=(bs[l>>6]>>(l&63))&1; irr[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 l=0;l<cap;l++) if((bs[l>>6]>>(l&63))&1) irr[d][nirr[d]++]=(1ull<<d)|l; free(bs); }
}
static u64 pmul(u64 a,u64 b){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; } return r; }
static int mob(int n){ int r=1; for(int q=2;q*q<=n;q++) if(n%q==0){ n/=q; if(n%q==0) return 0; r=-r; } if(n>1) r=-r; return r; }
static long double Icount(int d){ long double s=0; for(int k=1;k<=d;k++) if(d%k==0) s+=mob(k)*ldexpl(1.0L,d/k); return s/d; }
static int m; static double *F, *H; static long double total;
static u64 *pr; static int npr;
static void fwht(double *a,u64 n){ for(u64 h=1;h<n;h<<=1) for(u64 i=0;i<n;i+=2*h) for(u64 j=i;j<i+h;j++){ double x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
static void do_d(u64 d,int D,double gam){
  int k=m-D; u64 M=1ull<<k; H[0]=0;
  for(u64 x=1;x<M;x++) H[x]=F[pmul(d,x)];
  fwht(H,M); long double s=0; for(u64 v=0;v<M;v++) s+=(long double)H[v]*H[v]*H[v];
  total+=gam*s/M;
}
static void rec(int start,u64 d,int D,double gam){
  do_d(d,D,gam);
  for(int i=start;i<npr;i++){ int e=dg(pr[i]); if(D+e>m-2) break; double q=(double)(1ull<<e);
    double r1=(q-1)/(q-3), r2=(q-2)/(q-3); rec(i+1,pmul(d,pr[i]),D+e,gam*(r1/(r2*r2*r2)-1)); }
}
int main(int argc,char**argv){
  int n=atoi(argv[1]); m=n-2; u64 N=1ull<<m;
  build_small(m-1);
  long double K3=16, S0=4;
  for(int d=2;d<=62;d++){ long double q=ldexpl(1.0L,d), Id=Icount(d);
    K3*=expl(Id*(log1pl(-3.0L/q)-3*log1pl(-1.0L/q))); S0*=expl(Id*log1pl(-1.0L/((q-1)*(q-1)))); }
  F=malloc(N*8); double *S2=malloc(N*8); for(u64 g=0;g<N;g++){ F[g]=1; S2[g]=1; }
  for(int e=2;e<=m-1;e++){ double q=(double)(1ull<<e), r2=(q-2)/(q-3), s2=(q-1)/(q-2); int kmax=m-1-e; u64 cnt=1ull<<(kmax+1);
    for(u64 i=0;i<nirr[e];i++){ u64 P=irr[e][i], g=P; for(u64 s=1;s<cnt;s++){ F[g]*=r2; S2[g]*=s2; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=P<<j; } } } }
  long double sumS=0; for(u64 g=1;g<N;g++) sumS+=S0*S2[g]; free(S2);
  npr=0; for(int e=2;e<=m-1;e++) npr+=nirr[e]; pr=malloc(npr*8); npr=0; for(int e=2;e<=m-1;e++) for(u64 i=0;i<nirr[e];i++) pr[npr++]=irr[e][i];
  H=malloc(N*8); total=0; rec(0,1,0,1.0);
  long double I=Icount(n), q=ldexpl(1.0L,n);
  long double sumS3=K3*total, base=I*I/q, base3=I*I*I/(q*q);
  long double r2=q*(I*(I-1)/(base*sumS)-1), r3=q*(I*(I-1)*(I-2)/(base3*sumS3)-1);
  printf("n %d I %.0Lf sumS %.6Lf (2^n-n-2 %.0Lf) K3 %.15Lf sumS3 %.10Le r2 %.6Lf r3 %.6Lf 3r2 %.6Lf r3-3r2 %+.6Lf\n",n,I,sumS,q-n-2,K3,sumS3,r2,r3,3*r2,r3-3*r2);
  return 0; }
