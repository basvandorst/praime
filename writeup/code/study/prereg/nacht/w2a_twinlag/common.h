#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irrlist[40]; static u64 nirr[40];
static const char *ADIR="/home/bas/tien-experimenten/nacht/w1b_discovery/data";
static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}
static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){ u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 l=0;l<cap;l++) c+=(bs[l>>6]>>(l&63))&1; irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 l=0;l<cap;l++) if((bs[l>>6]>>(l&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|l; free(bs); }
}
static int dg(u64 g){ return 63-__builtin_clzll(g); }
static float *makeS(int m){ u64 M=1ull<<m; float *S=malloc(M*4); for(u64 g=0;g<M;g++) S[g]=1;
  for(int e=2;e<=m-1;e++){ float fac=((double)(1L<<e)-1)/((double)(1L<<e)-2); int kmax=m-1-e; u64 cnt=1ull<<(kmax+1);
    for(u64 i=0;i<nirr[e];i++){ u64 P=irrlist[e][i], g=P; for(u64 s=1;s<cnt;s++){ S[g]*=fac; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=P<<j; } } } }
  return S; }
static uint32_t *loadA(const char *dir,int n){ u64 M=1ull<<(n-2); char fn[256]; uint32_t *A=malloc(M*4);
  snprintf(fn,256,"%s/A_%d.bin",dir,n); FILE*f=fopen(fn,"rb"); if(!f||fread(A,4,M,f)!=M){fprintf(stderr,"A %d\n",n);exit(1);} fclose(f); return A; }
static float *makeR(uint32_t *A,float *S,int n){ u64 M=1ull<<(n-2); double sa[64]={0},ss[64]={0};
  for(u64 g=1;g<M;g++){ sa[dg(g)]+=A[g]; ss[dg(g)]+=S[g]; }
  float *R=malloc(M*4); R[0]=0; for(u64 g=1;g<M;g++){ double c=sa[dg(g)]/ss[dg(g)]; R[g]=(A[g]-c*S[g])/sqrt(c*S[g]); } return R; }
static double corr_range(float *X,float *Y,u64 lo,u64 hi){ double sx=0,sy=0,sxx=0,syy=0,sxy=0; double c=0;
  for(u64 g=lo;g<hi;g++){ double x=X[g],y=Y[g]; sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;c++; }
  return (sxy/c-sx/c*sy/c)/sqrt((sxx/c-sx*sx/c/c)*(syy/c-sy*sy/c/c)); }
