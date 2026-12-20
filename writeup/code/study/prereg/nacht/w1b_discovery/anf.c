#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
  int n=atoi(argv[1]), m=n-2, mod=atoi(argv[2]), shift=atoi(argv[3]);
  long M=1L<<m; char fn[64]; snprintf(fn,64,"data/A_%d.bin",n);
  uint32_t *A=malloc(M*4); FILE*f=fopen(fn,"rb"); fread(A,4,M,f); fclose(f);
  unsigned char *b=malloc(M);
  for(long g=0;g<M;g++) b[g]=((A[g]>>shift)&1);
  for(long h=1;h<M;h<<=1) for(long i=0;i<M;i+=h<<1) for(long j=i;j<i+h;j++) b[j+h]^=b[j];
  int maxdeg=0; long cnt[64]={0};
  for(long g=0;g<M;g++) if(b[g]){ int d=__builtin_popcountl(g); cnt[d]++; if(d>maxdeg) maxdeg=d; }
  printf("n %d bit %d anf-degree %d  monomials by degree:",n,shift,maxdeg);
  for(int d=0;d<=maxdeg;d++) printf(" %ld",cnt[d]); printf("\n");
  return 0;
}
