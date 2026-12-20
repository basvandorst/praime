#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irrlist[40]; static u64 nirr[40];
static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}
static int dg(long g){ return 63-__builtin_clzl(g); }
static float *R[40];
static void ld(int n){ int m=n-2; long M=1L<<m; char fn[64];
  uint32_t *A=malloc(M*4); snprintf(fn,64,"data/A_%d.bin",n); FILE*f=fopen(fn,"rb"); if(!f||fread(A,4,M,f)!=(size_t)M){fprintf(stderr,"A %d\n",n);exit(1);} fclose(f);
  float *S=malloc(M*4); for(long g=0;g<M;g++) S[g]=1;
  for(int e=2;e<=m-1;e++){ float fac=((double)(1L<<e)-1)/((double)(1L<<e)-2); int kmax=m-1-e; u64 cnt=1ull<<(kmax+1);
    for(u64 i=0;i<nirr[e];i++){ u64 P=irrlist[e][i], g=P; for(u64 s=1;s<cnt;s++){ S[g]*=fac; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=P<<j; } } } }
  double sa[40]={0},ss[40]={0}; long zeros=0; uint32_t mn=~0u;
  for(long g=1;g<M;g++){ sa[dg(g)]+=A[g]; ss[dg(g)]+=S[g]; if(!A[g]) zeros++; if(A[g]<mn) mn=A[g]; }
  printf("n %d zeros %ld minA %u\n",n,zeros,mn);
  R[n]=malloc(M*4); R[n][0]=0; for(long g=1;g<M;g++){ double c=sa[dg(g)]/ss[dg(g)]; R[n][g]=(A[g]-c*S[g])/sqrt(c*S[g]); }
  free(A); free(S); }
int main(int argc,char**argv){ int lo=atoi(argv[1]), hi=atoi(argv[2]);
  for(int d=1; d<=hi-3; d++){ u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 l=0;l<cap;l++) c+=(bs[l>>6]>>(l&63))&1; irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 l=0;l<cap;l++) if((bs[l>>6]>>(l&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|l; free(bs); }
  for(int n=lo;n<=hi;n++) ld(n);
  for(int k=1;k<=5;k++){ printf("lag %d:",k); for(int a=lo;a+k<=hi;a++){ long M=1L<<(a-2); double sx=0,sy=0,sxx=0,syy=0,sxy=0; long c=0;
    for(long g=1;g<M;g++){ double x=R[a][g], y=R[a+k][g]; sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;c++; }
    double r=(sxy/c-sx/c*sy/c)/sqrt((sxx/c-sx*sx/c/c)*(syy/c-sy*sy/c/c)); printf(" (%d,%d)%.4f[x(n+.5)=%.2f]",a,a+k,r,r*(a+0.5)); } printf("\n"); }
  return 0; }
