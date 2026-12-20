#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef int64_t i64; typedef uint64_t u64;
static void fwht(i64 *a,u64 len){
  for(u64 h=1; h<len; h<<=1) for(u64 i=0;i<len;i+=h<<1) for(u64 j=i;j<i+h;j++){ i64 x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; }
}
int main(int argc,char**argv){
  int n=atoi(argv[1]); u64 N=1ull<<n;
  signed char *mu=malloc(N); FILE *f=fopen(argv[2],"rb"); fread(mu,1,N,f); fclose(f);
  i64 *a=malloc(N*8);
  for(int i=-1;i<n;i++) for(int j=(i<0?-1:i+1); j<n; j++){
    if(i<0 && j>=0) continue;
    for(u64 x=0;x<N;x++){ int s=(i>=0 && ((x>>i)&1) && ((x>>j)&1)); a[x]= s? -mu[x]:mu[x]; }
    fwht(a,N);
    i64 best=0; u64 arg=0; double s4=0;
    for(u64 x=0;x<N;x++){ i64 v=a[x]<0?-a[x]:a[x]; if(v>best){best=v;arg=x;} }
    printf("%d %d max %lld arg %llx ratio_n %.5f ratio_sqrt %.3f\n",i,j,(long long)best,(unsigned long long)arg,(double)best/N,(double)best/sqrt((double)N));
    if(i<0) { int cnt=0; for(u64 x=0;x<N;x++){ i64 v=a[x]<0?-a[x]:a[x]; if(v>4*sqrt((double)N)) { if(cnt<30) printf("  big %llx %lld\n",(unsigned long long)x,(long long)a[x]); cnt++; } } printf("  nbig(>4sqrtN) %d\n",cnt); }
  }
  return 0;
}
