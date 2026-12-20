#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128;
int main(int argc,char**argv){
  int LIM=atoi(argv[1]);
  char *s=calloc(LIM+1,1); int *pr=malloc(sizeof(int)*LIM); int np=0;
  for(int i=2;i<=LIM;i++){ if(!s[i]){pr[np++]=i; for(long j=(long)i*i;j<=LIM;j+=i) s[j]=1;} }
  u128 *ps=malloc(sizeof(u128)*(np+1)); ps[0]=0;
  for(int i=0;i<np;i++){ u128 p=pr[i]; ps[i+1]=ps[i]+p*p*p; }
  long found=0;
  for(int i=0;i<np;i++) for(int j=i+2;j<=np;j++){
    u128 S=ps[j]-ps[i];
    long double c=cbrtl((long double)S);
    u128 r=(u128)(c+0.5L);
    for(u128 t=r-1;t<=r+1;t++) if(t*t*t==S){
      unsigned long long hi=(unsigned long long)(S>>64), lo=(unsigned long long)S;
      printf("primes %d..%d (%d terms) sum=cube of %llu\n",pr[i],pr[j-1],j-i,(unsigned long long)t);
      found++;
    }
  }
  printf("np=%d found=%ld\n",np,found);
}
