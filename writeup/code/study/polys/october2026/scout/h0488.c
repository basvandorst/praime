#include <stdio.h>
#include <stdlib.h>
typedef unsigned __int128 u128;
static int pd(u128 x){ int d=0; while(x){ int r=(int)(x%10); if(r!=2&&r!=3&&r!=5&&r!=7) return 0; x/=10; d++;} return d; }
static void pr(u128 x){ char b[50]; int i=49; b[i]=0; do{ b[--i]='0'+(int)(x%10); x/=10;}while(x); printf("%s",b+i); }
int main(int argc,char**argv){
  int P[30]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113};
  int nmax=atoi(argv[1]);
  for(int n=2;n<=nmax;n++){
    u128 tot=1; for(int i=0;i<n;i++) tot*=P[i];
    unsigned long N=1UL<<(n-1);
    for(unsigned long m=0;m<N;m++){
      u128 a=1; for(int i=0;i<n-1;i++) if(m>>i&1) a*=P[i];
      u128 b=tot/a; u128 d=a>b?a-b:b-a;
      if(d>337355573ULL && pd(d)){ printf("%d ",n); pr(d); printf(" mask %lu\n",m); }
    }
  }
}
