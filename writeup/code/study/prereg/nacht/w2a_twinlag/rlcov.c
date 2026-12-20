#include "common.h"
int main(int argc,char**argv){ const char *ada=argv[1]; int a=atoi(argv[2]); const char *adb=argv[3]; int b=atoi(argv[4]); int T=atoi(argv[5]); const char *fa=argv[6], *fb=argv[7];
  build_small(b-3); float *S=makeS(b-2);
  uint32_t *A=loadA(ada,a); float *Ra=makeR(A,S,a); free(A); A=loadA(adb,b); float *Rb=makeR(A,S,b); free(A);
  u64 M=1ull<<(a-2); FILE *f1=fopen(fa,"rb"), *f2=fopen(fb,"rb"); float *x=malloc((T+1)*4), *y=malloc((T+1)*4);
  double N=M-1; double sR[2]={0}, sL[2][20]={{0}}, cRR=0, vRa=0, vRb=0, cLL[20]={0}, vLa[20]={0}, vLb[20]={0}, cEE[20]={0}, vEa[20]={0}, vEb[20]={0};
  double sE[2][20]={{0}};
  for(u64 g=0;g<M;g++){ if(fread(x,4,T+1,f1)!=(size_t)(T+1)||fread(y,4,T+1,f2)!=(size_t)(T+1)){fprintf(stderr,"short\n");return 1;} if(!g) continue;
    double ra=Ra[g], rb=Rb[g]; sR[0]+=ra; sR[1]+=rb; cRR+=ra*rb; vRa+=ra*ra; vRb+=rb*rb; double la=0, lb=0;
    for(int D=2;D<=T;D++){ la+=x[D]; lb+=y[D]; sL[0][D]+=la; sL[1][D]+=lb; cLL[D]+=la*lb; vLa[D]+=la*la; vLb[D]+=lb*lb;
      double ea=ra-la, eb=rb-lb; sE[0][D]+=ea; sE[1][D]+=eb; cEE[D]+=ea*eb; vEa[D]+=ea*ea; vEb[D]+=eb*eb; } }
  double cov=cRR/N-sR[0]*sR[1]/N/N, va=vRa/N-sR[0]*sR[0]/N/N, vb=vRb/N-sR[1]*sR[1]/N/N;
  printf("(%d,%d) cov %.5f corr %.4f Va %.4f Vb %.4f\n",a,b,cov,cov/sqrt(va*vb),va,vb);
  for(int D=3;D<=T;D++){ double cl=cLL[D]/N-sL[0][D]*sL[1][D]/N/N, ce=cEE[D]/N-sE[0][D]*sE[1][D]/N/N, wa=vEa[D]/N-sE[0][D]*sE[0][D]/N/N, wb=vEb[D]/N-sE[1][D]*sE[1][D]/N/N;
    printf("  D<=%d cov(Llin) %.5f | resid: cov %.5f corr %.4f varA %.4f varB %.4f\n",D,cl,ce,ce/sqrt(wa*wb),wa,wb); }
  return 0; }
