#include "common.h"
int main(){ const char *W="/home/bas/tien-experimenten/nacht/w1b_discovery/data", *M27="/home/bas/tien-experimenten/nacht/w2a_twinlag/data";
  build_small(24); float *S=makeS(25); static float *R[40];
  for(int n=15;n<=21;n++){ uint32_t *A=loadA(W,n); R[n]=makeR(A,S,n); free(A); }
  uint32_t *A=loadA(M27,27); R[27]=makeR(A,S,27); free(A);
  for(int a=15;a<=21;a++) printf("(%d,27) corr %.5f\n",a,corr_range(R[a],R[27],1,1ull<<(a-2)));
  return 0; }
