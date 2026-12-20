#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
int N,H,pr[400],mask[400],pos[400];
int bad(int a,int b){return (mask[a]&mask[b])!=0;}
int nb[400][3];
int costv(int i){int c=0;for(int k=0;k<3;k++) c+=bad(pos[i],pos[nb[i][k]]);return c;}
int main(int argc,char**argv){
  N=atoi(argv[1]); double tlim=atof(argv[2]); unsigned seed=argc>3?atoi(argv[3]):1; srand(seed); H=N/2;
  int c=0; for(int n=2;c<N;n++){int ok=1;for(int d=2;d*d<=n;d++) if(n%d==0){ok=0;break;} if(ok){pr[c]=n;int m=0,x=n;while(x){m|=1<<(x%10);x/=10;}mask[c]=m;c++;}}
  for(int i=0;i<N;i++){nb[i][0]=(i+1)%N;nb[i][1]=(i+N-1)%N;nb[i][2]=(i+H)%N;pos[i]=i;}
  if(argc>4){int e=0,o=1;int tmp[400];for(int k=0;k<N;k++){if(mask[k]&2){tmp[e]=k;e+=2;}else{tmp[o]=k;o+=2;}} if(e!=N&&e!=N+1){printf("class mismatch %d %d\n",e,o);return 1;} for(int k=0;k<N;k++)pos[k]=tmp[k];
 for(int r=0;r<100000;r++){int i=rand()%N,j=rand()%N; if((i-j)%2) continue; int t=pos[i];pos[i]=pos[j];pos[j]=t;}}
else for(int i=N-1;i>0;i--){int j=rand()%(i+1);int t=pos[i];pos[i]=pos[j];pos[j]=t;}
  int cost=0; for(int i=0;i<N;i++) cost+=costv(i); cost/=2;
  double T=2.0; clock_t st=clock(); long it=0; int best=cost;
  while(cost>0){
    it++; if((it&0xFFFF)==0){ if((double)(clock()-st)/CLOCKS_PER_SEC>tlim) break; T*=0.999; if(T<0.05) T=0.6;}
    int i=rand()%N,j=rand()%N; if(i==j) continue; if(argc>4 && ((i-j)&1)) continue;
    int before=costv(i)+costv(j) - ( (nb[i][0]==j||nb[i][1]==j||nb[i][2]==j) ? bad(pos[i],pos[j]):0);
    int t=pos[i];pos[i]=pos[j];pos[j]=t;
    int after=costv(i)+costv(j) - ( (nb[i][0]==j||nb[i][1]==j||nb[i][2]==j) ? bad(pos[i],pos[j]):0);
    int d=after-before;
    if(d<=0 || exp(-d/T)>(double)rand()/RAND_MAX) {cost+=d; if(cost<best) best=cost;}
    else {t=pos[i];pos[i]=pos[j];pos[j]=t;}
  }
  printf("N=%d cost=%d best=%d it=%ld\n",N,cost,best,it);
  if(cost==0){for(int i=0;i<N;i++) printf("%d ",pr[pos[i]]); printf("\n");}
}
