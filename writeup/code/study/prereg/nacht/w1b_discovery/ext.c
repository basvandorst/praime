#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irrlist[40]; static u64 nirr[40];
static int isirr(u64 f,int d){ for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){ u64 a=f,b=irrlist[e][i]; while(a && 63-__builtin_clzll(a)>=e) a^=b<<(63-__builtin_clzll(a)-e); if(!a) return 0; } return 1; }
int main(int argc,char**argv){
  int n=atoi(argv[1]), m=n-2; long M=1L<<m; char fn[64];
  for(int d=1; d<=m; d++){ nirr[d]=0; irrlist[d]=malloc(8*((1L<<d)/d+2)); for(u64 l=0;l<(1ull<<d);l++){ u64 f=(1ull<<d)|l; if(isirr(f,d)) irrlist[d][nirr[d]++]=f; } }
  snprintf(fn,64,"data/A_%d.bin",n); uint32_t *A=malloc(M*4); FILE*f=fopen(fn,"rb"); if(fread(A,4,M,f)!=(size_t)M) return 1; fclose(f);
  double *S=malloc(M*8); for(long g=0;g<M;g++) S[g]=1;
  for(int e=2;e<=m-1;e++){ double fac=((double)(1L<<e)-1)/((double)(1L<<e)-2); int kmax=m-1-e; u64 cnt=1ull<<(kmax+1);
    for(u64 i=0;i<nirr[e];i++){ u64 P=irrlist[e][i], g=P; for(u64 s=1;s<cnt;s++){ S[g]*=fac; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=P<<j; } } } }
  double sA=0,sS=0; for(long g=1;g<M;g++){ sA+=A[g]; sS+=S[g]; }
  double c=sA/sS;
  FILE *o; snprintf(fn,64,"data/S_%d.bin",n); o=fopen(fn,"wb"); fwrite(S,8,M,o); fclose(o);
  long bestA=1,bestR=1,worstR=1,zeros=0; double bR=-1e9,wR=1e9;
  for(long g=1;g<M;g++){ double r=A[g]/(c*S[g]); if(A[g]>A[bestA]) bestA=g; if(r>bR){bR=r;bestR=g;} if(r<wR){wR=r;worstR=g;} if(!A[g]) zeros++; }
  printf("n %d c %.4f zeros %ld argmaxA g=%ld A=%u S=%.4f | argmaxR g=%ld r=%.4f A=%u | argminR g=%ld r=%.4f A=%u\n",n,c,zeros,bestA,A[bestA],S[bestA],bestR,bR,A[bestR],worstR,wR,A[worstR]);
  return 0;
}
