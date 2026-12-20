#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  int L=atoi(argv[1]); u64 M=strtoull(argv[2],0,10);
  int h=(L+1)/2; u64 w[20]; u64 p10[20]; p10[0]=1; for(int i=1;i<20;i++)p10[i]=p10[i-1]*10;
  for(int i=0;i<h;i++){ int j=L-1-i; w[i]= (i==j)? p10[i] : p10[i]+p10[j]; }
  u64 lo=p10[h-1], hi=p10[h];
  for(u64 x=lo;x<hi;x++){
    u64 v=0,y=x; int i=h-1; while(y){v+=(y%10)*w[i]; y/=10; i--;}
    if(v%M==1) printf("%llu\n",v);
  }
}
