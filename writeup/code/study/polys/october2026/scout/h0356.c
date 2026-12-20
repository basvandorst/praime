#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
int P[2000],np,K,M,sel[64],cnt[8000];
int main(int argc,char**argv){
  K=atoi(argv[1]); M=atoi(argv[2]); double tl=atof(argv[3]); srand(atoi(argv[4]));
  for(int n=2;n<=M;n++){int ok=1;for(int d=2;d*d<=n;d++) if(n%d==0){ok=0;break;} if(ok)P[np++]=n;}
  int used[2000]={0};
  for(int i=0;i<K;i++){int j;do j=rand()%np;while(used[j]);used[j]=1;sel[i]=j;}
  int cost=0;
  for(int i=0;i<K;i++)for(int j=i;j<K;j++){int s=P[sel[i]]+P[sel[j]]; cost+=cnt[s]; cnt[s]++;}
  double T=0.4; clock_t st=clock(); long it=0;
  while(cost>0){
    it++; if((it&0xFFFF)==0){ if((double)(clock()-st)/CLOCKS_PER_SEC>tl) break; T*=0.9995; if(T<0.03)T=0.3;}
    int i=rand()%K,nj; do nj=rand()%np; while(used[nj]);
    int old=sel[i]; int d=0;
    for(int j=0;j<K;j++){int s=P[old]+P[sel[j]]; cnt[s]--; d-=cnt[s];}
    sel[i]=nj;
    for(int j=0;j<K;j++){int s=P[nj]+P[sel[j]]; d+=cnt[s]; cnt[s]++;}
    if(d<=0||exp(-d/T)>(double)rand()/RAND_MAX){cost+=d;used[old]=0;used[nj]=1;}
    else{ for(int j=0;j<K;j++){int s=P[nj]+P[sel[j]]; cnt[s]--;} sel[i]=old; for(int j=0;j<K;j++){int s=P[old]+P[sel[j]]; cnt[s]++;} }
  }
  int mx=0; for(int i=0;i<K;i++) if(P[sel[i]]>mx) mx=P[sel[i]];
  printf("K=%d M=%d cost=%d max=%d :",K,M,cost,mx); if(cost==0) for(int i=0;i<K;i++) printf(" %d",P[sel[i]]); printf("\n");
}
