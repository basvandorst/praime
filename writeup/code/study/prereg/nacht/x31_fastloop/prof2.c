#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irr[40]; static u64 nirr[40];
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
static u64 pmul(u64 a,u64 b){ u64 r=0; while(b){ if(b&1) r^=a; a<<=1; b>>=1; } return r; }
static void fwhtd(double *a, long n){ for(long h=1;h<n;h<<=1) for(long i=0;i<n;i+=2*h) for(long j=i;j<i+h;j++){ double x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
static void fwhti(int64_t *a, long n){ for(long h=1;h<n;h<<=1) for(long i=0;i<n;i+=2*h) for(long j=i;j<i+h;j++){ int64_t x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
static int m; static u64 N;
static double *F1, *Sp; static unsigned char *p2;
static double *a0,*a1,*w0,*w1;
static long double Hc[40][40];
static u64 *prl; static int *prd; static long double *prdel; static int npr;
static void process(u64 e,long double dl,int D){
  int M=m-D; if(M<2) return; long n=1L<<M; u64 v=0;
  for(long i=1;i<n;i++){ v^=e<<__builtin_ctzl(i); long x=i^(i>>1); a0[x]=F1[v]; a1[x]=p2[v]?F1[v]:0.0; }
  for(int j=1;j<M;j++){ long sz=1L<<j;
    memcpy(w0,a0+sz,sz*8); memcpy(w1,a1+sz,sz*8); fwhtd(w0,sz); fwhtd(w1,sz);
    for(long i=0;i<sz;i++){ w1[i]*=w0[i]; w0[i]*=w0[i]; }
    fwhtd(w0,sz); fwhtd(w1,sz); double inv=1.0/sz;
    long double acc[40]; for(int k=0;k<j;k++) acc[k]=0;
    for(int k=0;k<j;k++){ long double s=0; for(long d=1L<<k; d<(2L<<k); d++){
        double X0=w0[d]*inv, X1=w1[d]*inv;
        s += (128.0/81.0)*(2.0*a0[d]*X1 + a1[d]*X0) - (64.0/27.0)*a1[d]*X1; }
      Hc[j+D][k+D]+=dl*s; }
  }
}
static void dfs(int start,u64 e,long double dl,int D){
  process(e,dl,D);
  for(int i=start;i<npr;i++){ if(D+prd[i]>m-2) break; dfs(i+1,pmul(e,prl[i]),dl*prdel[i],D+prd[i]); }
}
static long double irrcountl(int d){ long double s=0; for(int e=1;e<=d;e++){ if(d%e) continue; int mu=1,x=e; for(int q=2;q*q<=x;q++){ if(x%q) continue; x/=q; if(x%q==0){mu=0;break;} mu=-mu; } if(mu&&x>1) mu=-mu; if(!mu) continue; s+=(long double)mu*powl(2.0L,(long double)(d/e)); } return s/d; }
int main(int argc,char**argv){
  int n=atoi(argv[1]); m=n-2; N=1ull<<m;
  int bd = n/2 > m-1 ? n/2 : m-1; build_small(bd);
  u64 *bs=sieve_bits(n); int64_t *W=malloc(N*8); unsigned char *ind=malloc(N); u64 I=0;
  for(u64 u=0;u<N;u++){ u64 l=3^(u<<1)^(u<<2); int b=(bs[l>>6]>>(l&63))&1; ind[u]=b; W[u]=b; I+=b; }
  free(bs);
  long double lS0=0,lC4=0; for(int d=2;d<=300;d++){ long double q=powl(2.0L,d), Id=irrcountl(d); lS0+=Id*log1pl(-1.0L/((q-1)*(q-1))); if(d>=3) lC4+=Id*log1pl((-6*q*q+4*q-1)/powl(q-1,4)); }
  long double S0=expl(lS0), C4=expl(lC4);
  F1=malloc(N*8); Sp=malloc(N*8); p2=calloc(N,1);
  for(u64 i=0;i<N;i++){ F1[i]=1.0; Sp[i]=(double)S0; }
  for(int d=2;d<=m-1;d++){ double q=ldexp(1.0,d), fs=(q-1)/(q-2), fa=(q-2)/(q-4);
    for(u64 i=0;i<nirr[d];i++){ u64 pi=irr[d][i]; u64 cnt=1ull<<(m-d), v=0;
      for(u64 s=1;s<cnt;s++){ v^=pi<<__builtin_ctzll(s); Sp[v]*=fs; if(d>=3) F1[v]*=fa; else p2[v]=1; } } }
  /* data: A(g) */
  fwhti(W,N); for(u64 v=0;v<N;v++) W[v]*=W[v]; fwhti(W,N); for(u64 v=0;v<N;v++) W[v]/=(int64_t)N;
  printf("n %d m %d N %llu I %llu S0p %.17Lg C4 %.17Lg\n",n,m,(unsigned long long)N,(unsigned long long)I,S0,C4);
  for(int j=0;j<m;j++){ long double sA=0,sA2=0,sSA=0,sS2=0,sS=0; for(u64 g=1ull<<j; g<(2ull<<j); g++){ long double A=W[g], S=Sp[g]; sA+=A; sA2+=A*A; sSA+=S*A; sS2+=S*S; sS+=S; }
    printf("class %d sA %.20Lg sA2 %.20Lg sSA %.20Lg sS2 %.20Lg sS %.20Lg\n",j,sA,sA2,sSA,sS2,sS); }
  free(W);
  /* data cells: M(J,k) */
  static long double Mc[40][40];
  { int64_t *T=malloc(N*8); int64_t *B=malloc(N*8); u64 *sq=malloc(N*8);
    for(u64 u=0;u<N;u++) T[u]=ind[u];
    for(int J=1;J<=m;J++){ u64 L=1ull<<J, h=L>>1;
      for(u64 i=0;i<N;i+=L) for(u64 j2=i;j2<i+h;j2++){ int64_t x=T[j2],y=T[j2+h]; T[j2]=x+y; T[j2+h]=x-y; }
      memset(sq,0,L*8);
      for(u64 i=0;i<N;i+=L){ for(u64 t=0;t<L;t++) B[t]=T[i+t]*T[i+t]; fwhti(B,L); for(u64 t=1;t<L;t++){ u64 a=(u64)(B[t]>>J); sq[t]+=a*a; } }
      for(int k=0;k<J;k++){ long double s=0; for(u64 d=1ull<<k; d<(2ull<<k); d++) s+=sq[d]; Mc[J][k]=s; } }
    free(T); free(B); free(sq); }
  for(int j=1;j<m;j++) for(int k=0;k<j;k++) printf("F %d %d %.20Lg\n",j,k,Mc[j+1][k]-Mc[j][k]);
  fflush(stdout);
  /* HL cells */
  npr=0; long tot=0; for(int d=3;d<=m-2;d++) tot+=nirr[d]; prl=malloc((tot+1)*8); prd=malloc((tot+1)*sizeof(int)); prdel=malloc((tot+1)*sizeof(long double));
  for(int d=3;d<=m-2;d++) for(u64 i=0;i<nirr[d];i++){ long double q=powl(2.0L,d), al=(q-2)/(q-4), be=(q-1)/(q-4); prl[npr]=irr[d][i]; prd[npr]=d; prdel[npr]=be/(al*al*al)-1; npr++; }
  a0=malloc(N*8); a1=malloc(N*8); w0=malloc(N*8); w1=malloc(N*8);
  dfs(0,1,1.0L,0);
  for(int j=1;j<m;j++) for(int k=0;k<j;k++) printf("H %d %d %.20Lg\n",j,k,C4*Hc[j][k]);
  return 0; }
