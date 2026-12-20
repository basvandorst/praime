#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 5
char isp[100000]; int g[N][N]; int S;
int lines[12][N][2];
static unsigned char seen[100000]; static int stamp[100000]; int cur=1;
int countp(){
  cur++; int c=0;
  for(int l=0;l<12;l++) for(int dir=0;dir<2;dir++){
    int d[N]; for(int k=0;k<N;k++){int kk=dir?N-1-k:k; d[k]=g[lines[l][kk][0]][lines[l][kk][1]];}
    for(int a=0;a<N;a++){ if(d[a]==0) continue; int v=0; for(int b=a;b<N;b++){ v=v*10+d[b]; if(isp[v]&&stamp[v]!=cur){stamp[v]=cur;c++;} } }
  }
  return c;
}
int pen(){int p=0; for(int l=0;l<12;l++){int s=0; for(int k=0;k<N;k++) s+=g[lines[l][k][0]][lines[l][k][1]]; p+=abs(s-S);} return p;}
int main(int argc,char**argv){
  S=atoi(argv[1]); double tl=atof(argv[2]); srand(atoi(argv[3])); double lam=atof(argv[4]);
  memset(isp,1,100000); isp[0]=isp[1]=0; for(int i=2;i*i<100000;i++) if(isp[i]) for(int j=i*i;j<100000;j+=i) isp[j]=0;
  int l=0; for(int r=0;r<N;r++,l++) for(int k=0;k<N;k++){lines[l][k][0]=r;lines[l][k][1]=k;}
  for(int c=0;c<N;c++,l++) for(int k=0;k<N;k++){lines[l][k][0]=k;lines[l][k][1]=c;}
  for(int k=0;k<N;k++){lines[10][k][0]=k;lines[10][k][1]=k;lines[11][k][0]=k;lines[11][k][1]=N-1-k;}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) g[i][j]=rand()%10;
  double score=countp()-lam*pen(); int best=0; int bg[N][N];
  double T=3; clock_t st=clock(); long it=0;
  while(1){ it++; if((it&0x3FFF)==0){ if((double)(clock()-st)/CLOCKS_PER_SEC>tl) break; T*=0.995; if(T<0.1) T=2;}
    int i=rand()%N,j=rand()%N,old=g[i][j],i2=-1,j2=-1;
    if(rand()%2){ g[i][j]=rand()%10; } else { i2=rand()%N; j2=rand()%N; g[i][j]=g[i2][j2]; g[i2][j2]=old; }
    int cp=countp(), pp=pen(); double ns=cp-lam*pp;
    if(ns>=score || exp((ns-score)/T)>(double)rand()/RAND_MAX){ score=ns; if(pp==0&&cp>best){best=cp; memcpy(bg,g,sizeof g);} }
    else { if(i2<0) g[i][j]=old; else { g[i2][j2]=g[i][j]; g[i][j]=old; } }
  }
  printf("S=%d best=%d\n",S,best); for(int i=0;i<N;i++){for(int j=0;j<N;j++) printf("%d ",bg[i][j]); printf("\n");}
}
