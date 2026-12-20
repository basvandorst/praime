#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXS 200000
static char isc[MAXS];
int R,N,NT; int tv[600][3]; int val[300]; int pos_tris[300][7]; int npt[300];
static int cnt[MAXS];
static unsigned long long rs=88172645463325252ULL; static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int sumt(int t){return val[tv[t][0]]+val[tv[t][1]]+val[tv[t][2]];}
int main(int argc,char**argv){
 R=atoi(argv[1]); double tlim=atof(argv[2]); rs^=atoi(argv[3])*2654435761ULL;
 for(int i=2;i<MAXS;i++) if(!isc[i]) for(long j=(long)i*i;j<MAXS;j+=i) isc[j]=1; isc[0]=isc[1]=1;
 N=R*(R+1)/2; int k=0; for(int p=3;k<N;p+=2) if(!isc[p]) val[k++]=p;
 int idx[40][40]; k=0; for(int r=0;r<R;r++)for(int c=0;c<=r;c++)idx[r][c]=k++;
 NT=0; for(int r=0;r<R-1;r++)for(int c=0;c<=r;c++){ tv[NT][0]=idx[r][c];tv[NT][1]=idx[r+1][c];tv[NT][2]=idx[r+1][c+1];NT++;
   if(c<r){tv[NT][0]=idx[r][c];tv[NT][1]=idx[r][c+1];tv[NT][2]=idx[r+1][c+1];NT++;}}
 for(int t=0;t<NT;t++)for(int j=0;j<3;j++){int p=tv[t][j]; pos_tris[p][npt[p]++]=t;}
 static int cls[300]; for(int r=0;r<R;r++)for(int c=0;c<=r;c++)cls[idx[r][c]]=(r+c)%3;
 { int pool1[300],n1=0,pool2[300],n2=0,pool0[4],n0=0; for(int i=0;i<N;i++){int v=val[i]; if(v%3==1)pool1[n1++]=v; else if(v%3==2)pool2[n2++]=v; else pool0[n0++]=v;}
   int rest[300],nr=0; int i1=0,i2=0;
   for(int i=0;i<N;i++) val[i]=0;
   for(int i=0;i<N;i++){ if(cls[i]==0 && i1<n1) val[i]=pool1[i1++]; else if(cls[i]==1 && i2<n2) val[i]=pool2[i2++]; }
   while(i1<n1)rest[nr++]=pool1[i1++]; while(i2<n2)rest[nr++]=pool2[i2++]; for(int j=0;j<n0;j++)rest[nr++]=pool0[j];
   for(int i=nr-1;i>0;i--){int j=xr()%(i+1);int x=rest[i];rest[i]=rest[j];rest[j]=x;}
   int q=0; for(int i=0;i<N;i++) if(!val[i]) val[i]=rest[q++];
 }
 #define OK(p,v) ((v)==3 || cls[p]==2 || (cls[p]==0 && (v)%3==1) || (cls[p]==1 && (v)%3==2))
 int S[600]; int cost=0;
 for(int t=0;t<NT;t++){S[t]=sumt(t);}
 for(int t=0;t<NT;t++){ cost+=isc[S[t]]; cost+= cnt[S[t]]>0; cnt[S[t]]++; }
 double T=2.0; clock_t st=clock(); long it=0;
 while(cost>0){
  it++; if((it&0xfffff)==0){ if((double)(clock()-st)/CLOCKS_PER_SEC>tlim) break; }
  T=0.08+0.8*exp(-(double)(it%100000000)/2e7);
  int a=xr()%N,b=xr()%N; if(xr()&1){ for(int tr=0;tr<60;tr++){int t=xr()%NT; if(isc[S[t]]||cnt[S[t]]>1){a=tv[t][xr()%3];break;}} } if(a==b)continue; if(!OK(a,val[b])||!OK(b,val[a])) continue;
  int aff[14],na=0; for(int i=0;i<npt[a];i++)aff[na++]=pos_tris[a][i];
  for(int i=0;i<npt[b];i++){int t=pos_tris[b][i],d=0;for(int j=0;j<na;j++)if(aff[j]==t)d=1; if(!d)aff[na++]=t;}
  int delta=0;
  for(int i=0;i<na;i++){int t=aff[i]; cnt[S[t]]--; delta-= isc[S[t]] + (cnt[S[t]]>0);}
  int x=val[a];val[a]=val[b];val[b]=x; int old[14];
  for(int i=0;i<na;i++){int t=aff[i]; old[i]=S[t]; S[t]=sumt(t); delta+= isc[S[t]] + (cnt[S[t]]>0); cnt[S[t]]++;}
  if(delta<=0 || (double)(xr()%1000000)/1e6 < exp(-delta/T)){ cost+=delta; }
  else { for(int i=0;i<na;i++){int t=aff[i]; cnt[S[t]]--;} x=val[a];val[a]=val[b];val[b]=x; for(int i=0;i<na;i++){int t=aff[i]; S[t]=old[i]; cnt[S[t]]++;} }
 }
 { int c2=0; static int cc[MAXS]; for(int t=0;t<NT;t++){int v=sumt(t); c2+=isc[v]; c2+=cc[v]>0; cc[v]++;} printf("R=%d cost=%d recomputed=%d it=%ld\n",R,cost,c2,it);}
 if(cost==0){ for(int i=0;i<N;i++)printf("%d ",val[i]); printf("\n");}
 return 0;}
