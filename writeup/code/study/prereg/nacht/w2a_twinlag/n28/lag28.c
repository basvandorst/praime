#include "../common.h"
static float *loadR(const char *fn,u64 M,float *S){ uint32_t *A=malloc(M*4); FILE*f=fopen(fn,"rb"); if(!f||fread(A,4,M,f)!=M){ fprintf(stderr,"read %s\n",fn); exit(1); } fclose(f);
  double sa[64]={0},ss[64]={0}; long double tot=0; for(u64 g=1;g<M;g++){ sa[dg(g)]+=A[g]; ss[dg(g)]+=S[g]; tot+=A[g]; }
  float *R=malloc(M*4); R[0]=0; for(u64 g=1;g<M;g++){ double c=sa[dg(g)]/ss[dg(g)]; R[g]=(A[g]-c*S[g])/sqrt(c*S[g]); } free(A); return R; }
int main(){ const char *W="/home/bas/tien-experimenten/nacht/w1b_discovery/data", *D="/home/bas/tien-experimenten/nacht/w2a_twinlag/data";
  build_small(24); u64 M=1ull<<25; float *S=makeS(25); char fn[256]; float *R[29];
  snprintf(fn,256,"%s/A_28.bin",D); R[28]=loadR(fn,M,S);
  snprintf(fn,256,"%s/A_27.bin",D); R[27]=loadR(fn,M,S);
  for(int n=25;n<=26;n++){ snprintf(fn,256,"%s/A_%d.bin",W,n); R[n]=loadR(fn,1ull<<(n-2),S); }
  for(int a=25;a<=27;a++){ int b=28; u64 Ma=1ull<<(a-2); double r=corr_range(R[a],R[b],1,Ma);
    double sa=0,sb=0,va=0,vb=0; for(u64 g=1;g<Ma;g++){ sa+=R[a][g]; sb+=R[b][g]; va+=R[a][g]*(double)R[a][g]; vb+=R[b][g]*(double)R[b][g]; } double N=Ma-1;
    printf("(%d,%d) corr %.5f Va %.4f Vb(range) %.4f |",a,b,r,va/N-sa*sa/N/N,vb/N-sb*sb/N/N);
    for(int j=a-3;j>=a-8;j--) printf(" j%d:%.4f",j,corr_range(R[a],R[b],1ull<<j,2ull<<j)); printf("\n"); }
  return 0; }
