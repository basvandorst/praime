#include "common.h"
int main(){ const char *W="/home/bas/tien-experimenten/nacht/w1b_discovery/data", *M27="/home/bas/tien-experimenten/nacht/w2a_twinlag/data";
  build_small(24); float *S=makeS(25); static float *R[40];
  for(int n=24;n<=27;n++){ uint32_t *A=loadA(n==27?M27:W,n); R[n]=makeR(A,S,n); free(A); }
  for(int a=24;a<=26;a++){ int b=27; u64 M=1ull<<(a-2); double r=corr_range(R[a],R[b],1,M);
    double sa=0,sb=0,va=0,vb=0; for(u64 g=1;g<M;g++){ sa+=R[a][g]; sb+=R[b][g]; va+=R[a][g]*(double)R[a][g]; vb+=R[b][g]*(double)R[b][g]; } double N=M-1;
    printf("(%d,%d) corr %.5f Va %.4f Vb(range) %.4f |",a,b,r,va/N-sa*sa/N/N,vb/N-sb*sb/N/N);
    for(int j=a-3;j>=a-8;j--) printf(" j%d:%.4f",j,corr_range(R[a],R[b],1ull<<j,2ull<<j)); printf("\n"); }
  { u64 M=1ull<<25; double s=0,v=0; for(u64 g=1;g<M;g++){ s+=R[27][g]; v+=R[27][g]*(double)R[27][g]; } printf("V27 full %.4f\n",v/(M-1)-s*s/(M-1)/(M-1)); }
  return 0; }
