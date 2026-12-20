#include "common.h"
static u64 pmodp(u64 a,u64 p){ int dp=dg(p); while(a && dg(a)>=dp) a^=p<<(dg(a)-dp); return a; }
int main(int argc,char**argv){ const char *da=argv[1]; int a=atoi(argv[2]); const char *db=argv[3]; int b=atoi(argv[4]);
  build_small(b-3); float *S=makeS(b-2); uint32_t *A=loadA(da,a); float *Ra=makeR(A,S,a); free(A); A=loadA(db,b); float *Rb=makeR(A,S,b); free(A);
  u64 qs[7]={7,11,13,19,25,31,37}; u64 M=1ull<<(a-2);
  double sx=0,sy=0,sxy=0,N=M-1; for(u64 g=1;g<M;g++){ sx+=Ra[g]; sy+=Rb[g]; sxy+=Ra[g]*(double)Rb[g]; } double call=sxy/N-sx*sy/N/N;
  printf("(%d,%d) cov_all %.5f |",a,b,call);
  for(int k=0;k<7;k++){ double s1[3]={0},s2[3]={0},s12[3]={0},n[3]={0};
    for(u64 g=1;g<M;g++){ int in=pmodp(g,qs[k])==0; s1[in]+=Ra[g]; s2[in]+=Rb[g]; s12[in]+=Ra[g]*(double)Rb[g]; n[in]++; }
    double c0=s12[0]/n[0]-s1[0]*s2[0]/n[0]/n[0], c1=s12[1]/n[1]-s1[1]*s2[1]/n[1]/n[1];
    printf(" q%llu: sub %.4f comp %.4f",(unsigned long long)qs[k],c1/call,c0/call); }
  printf("\n"); return 0; }
