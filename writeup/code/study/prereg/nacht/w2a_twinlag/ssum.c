#include "common.h"
int main(int argc,char**argv){ int hi=atoi(argv[1]); build_small(hi-3); float *S=makeS(hi-2);
  long double tot=0; u64 M=1ull<<(hi-2);
  for(u64 g=1;g<M;g++){ tot+=S[g]; u64 gp=g+1; if((gp&(gp-1))==0){ int n=dg(gp)+2; printf("n %d sumS %.10Le meanS %.10Le\n",n,tot,tot/(gp-1)); } }
  return 0; }
