#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
int N,G,pr[400],mask[400],pos[400],deg[400],nb[400][4];
int bad(int a,int b){return (mask[a]&mask[b])!=0;}
int costv(int i){int c=0;for(int k=0;k<deg[i];k++) c+=bad(pos[i],pos[nb[i][k]]);return c;}
int isnb(int i,int j){for(int k=0;k<deg[i];k++) if(nb[i][k]==j) return 1; return 0;}
int main(int argc,char**argv){
  G=atoi(argv[1]); N=G*G; double tlim=atof(argv[2]); srand(atoi(argv[3]));
  int c=0; for(int n=2;c<N;n++){int ok=1;for(int d=2;d*d<=n;d++) if(n%d==0){ok=0;break;} if(ok){pr[c]=n;int m=0,x=n;while(x){m|=1<<(x%10);x/=10;}mask[c]=m;c++;}}
  for(int r=0;r<G;r++)for(int s=0;s<G;s++){int i=r*G+s;deg[i]=0;
    if(r>0)nb[i][deg[i]++]=i-G; if(r<G-1)nb[i][deg[i]++]=i+G; if(s>0)nb[i][deg[i]++]=i-1; if(s<G-1)nb[i][deg[i]++]=i+1;}
  for(int i=0;i<N;i++)pos[i]=i;
  for(int i=N-1;i>0;i--){int j=rand()%(i+1);int t=pos[i];pos[i]=pos[j];pos[j]=t;}
  int cost=0; for(int i=0;i<N;i++) cost+=costv(i); cost/=2;
  double T=2.0; clock_t st=clock(); long it=0; int best=cost;
  while(cost>0){
    it++; if((it&0xFFFF)==0){ if((double)(clock()-st)/CLOCKS_PER_SEC>tlim) break; T*=0.999; if(T<0.05) T=0.6;}
    int i=rand()%N,j=rand()%N; if(i==j) continue;
    int adj=isnb(i,j);
    int before=costv(i)+costv(j)-(adj?bad(pos[i],pos[j]):0);
    int t=pos[i];pos[i]=pos[j];pos[j]=t;
    int after=costv(i)+costv(j)-(adj?bad(pos[i],pos[j]):0);
    int d=after-before;
    if(d<=0 || exp(-d/T)>(double)rand()/RAND_MAX) {cost+=d; if(cost<best) best=cost;}
    else {t=pos[i];pos[i]=pos[j];pos[j]=t;}
  }
  printf("G=%d cost=%d best=%d it=%ld\n",G,cost,best,it);
  if(cost==0){for(int r=0;r<G;r++){for(int s=0;s<G;s++) printf("%d ",pr[pos[r*G+s]]); printf("\n");}}
}
