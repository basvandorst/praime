#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64; typedef int64_t i64;
static void fwht(i64 *a,u64 len){ for(u64 h=1; h<len; h<<=1) for(u64 i=0;i<len;i+=h<<1) for(u64 j=i;j<i+h;j++){ i64 x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
int main(int argc,char**argv){
  int n=atoi(argv[1]); u64 N=1ull<<n;
  signed char *mu=malloc(N); FILE *f=fopen(argv[2],"rb"); if(fread(mu,1,N,f)!=N) return 1; fclose(f);
  double *acc=calloc(N,sizeof(double)); i64 *a=malloc(N*8); int cnt=0; u64 h;
  FILE *hl=fopen(argv[3],"r");
  while(fscanf(hl,"%llu",(unsigned long long*)&h)==1){
    i64 n2=0; for(u64 x=0;x<N;x++){ a[x]=mu[x]*mu[x^h]; n2+=a[x]*a[x]; }
    fwht(a,N); for(u64 x=0;x<N;x++) a[x]*=a[x]; fwht(a,N);
    for(u64 c=0;c<N;c++) acc[c]+=(double)(a[c]>>n)/(double)n2;
    cnt++;
  }
  double tot=0; for(u64 c=0;c<N;c++) tot+=acc[c]/cnt;
  printf("count %d  sum_c meanA(c) = %.4f (= mean C^2/N2)\n",cnt,tot);
  FILE *o=fopen(argv[4],"wb"); for(u64 c=0;c<N;c++){ float v=(float)(acc[c]/cnt); fwrite(&v,4,1,o);} fclose(o);
  return 0;
}
