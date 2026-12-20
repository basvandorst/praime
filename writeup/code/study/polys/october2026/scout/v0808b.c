#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  int L=atoi(argv[1]); int nm=argc-2; u64 M[16]; for(int i=0;i<nm;i++)M[i]=strtoull(argv[2+i],0,10);
  int h=(L+1)/2; u64 w[20]; u64 p10[20]; p10[0]=1; for(int i=1;i<20;i++)p10[i]=p10[i-1]*10;
  for(int i=0;i<h;i++){ int j=L-1-i; w[i]= (i==j)? p10[i] : p10[i]+p10[j]; }
  u64 total=9*p10[h-1];
  int d[20]; for(int i=0;i<h;i++)d[i]=0; d[0]=1; u64 v=w[0];
  for(u64 x=0;x<total;x++){
    for(int i=0;i<nm;i++) if(v%M[i]==1){ printf("%llu %llu\n",v,M[i]); break; }
    int i=h-1; while(1){ d[i]++; v+=w[i]; if(d[i]<10)break; d[i]=0; v-=10*w[i]; i--; if(i<0)break; }
  }
}
