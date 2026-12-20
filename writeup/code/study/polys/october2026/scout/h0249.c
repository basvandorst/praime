#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powm(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulm(r,a,m);a=mulm(a,a,m);e>>=1;}return r;}
static int isprime(u64 n){
  static const int sp[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
  for(int i=0;i<25;i++){if(n%sp[i]==0)return n==(u64)sp[i];}
  u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){u64 x=powm(B[i],d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulm(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}
  return 1;}
static int dmask(u64 x,int len){int m=0;for(int i=0;i<len;i++){m|=1<<(x%10);x/=10;}return m;}
static int ndig(u64 x){int k=0;do{k++;x/=10;}while(x);return k;}
static u64 *Hs,*Ls;static int nH,nL,cap=2000000;
static int need,len,lead;static u64 *out;static int *nout;
static void gen(int pos,int mask,u64 val){
  if(pos==len){if((mask&need)==need){ if(out==Ls){int ld=val%10; if(!(ld==1||ld==3||ld==7||ld==9))return;} out[(*nout)++]=val;}return;}
  int missing=__builtin_popcount(need&~mask);
  if(missing>len-pos)return;
  for(int d=0;d<10;d++){ if(pos==0&&lead&&d==0)continue; gen(pos+1,mask|(1<<d),val*10+d);}
}
static int bs(u64*a,int n,u64 x){int lo=0,hi=n-1;while(lo<=hi){int m=(lo+hi)/2;if(a[m]==x)return m;if(a[m]<x)lo=m+1;else hi=m-1;}return -1;}
static signed char *memo;
static int P(int i,int j,u64 p10){size_t k=(size_t)i*nL+j;if(memo[k]<0)memo[k]=isprime(Hs[i]*p10+Ls[j]);return memo[k];}
int main(int argc,char**argv){
  int h=atoi(argv[1]),l=atoi(argv[2]),s=atoi(argv[3]);u64 bound=strtoull(argv[4],0,10);
  int smin=argc>5?atoi(argv[5]):0,smax=argc>6?atoi(argv[6]):1024;
  u64 p10=1;for(int i=0;i<l;i++)p10*=10;
  Hs=malloc(sizeof(u64)*cap);Ls=malloc(sizeof(u64)*cap);
  long found=0;
  for(int S=smin;S<smax&&S<1024;S++){ if(__builtin_popcount(S)!=s)continue;
    need=S;len=h;lead=1;out=Hs;nH=0;nout=&nH;gen(0,0,0);
    need=1023&~S;len=l;lead=0;out=Ls;nL=0;nout=&nL;gen(0,0,0);
    if(!nH||!nL)continue;
    memo=malloc((size_t)nH*nL);memset(memo,-1,(size_t)nH*nL);
    int *hd=malloc(sizeof(int)*nH*64),*hc=calloc(nH,sizeof(int));
    for(int i=0;i<nH;i++)for(int j=0;j<i;j++){u64 t=2*Hs[i]-Hs[j];int k=bs(Hs,nH,t);if(k>=0&&hc[i]<64){hd[i*64+hc[i]++]=j;}}
    int *ld=malloc(sizeof(int)*nL*64),*lc=calloc(nL,sizeof(int));
    for(int i=0;i<nL;i++)for(int j=0;j<i;j++){u64 t=2*Ls[i]-Ls[j];int k=bs(Ls,nL,t);if(k>=0&&lc[i]<64){ld[i*64+lc[i]++]=j;}}
    for(int i=0;i<nH;i++){ if(!hc[i])continue; if(Hs[i]*p10>=bound)break;
      for(int j=0;j<nL;j++){ if(!lc[j])continue; u64 c=Hs[i]*p10+Ls[j]; if(c>=bound)break;
        u64 m3=3*c; if(dmask(m3,ndig(m3))!=1023)continue;
        if(!P(i,j,p10))continue;
        for(int a=0;a<hc[i];a++){int i1=hd[i*64+a];int i2=bs(Hs,nH,2*Hs[i]-Hs[i1]);
          if(!P(i1,j,p10)||!P(i2,j,p10))continue;
          for(int b=0;b<lc[j];b++){int j1=ld[j*64+b];int j2=bs(Ls,nL,2*Ls[j]-Ls[j1]);
            if(!P(i,j1,p10)||!P(i,j2,p10))continue;
            if(P(i1,j1,p10)&&P(i1,j2,p10)&&P(i2,j1,p10)&&P(i2,j2,p10)){
              found++;printf("SOL S=%d c=%llu a=%llu b=%llu sum=%llu\n",S,c,(Hs[i]-Hs[i1])*p10,Ls[j]-Ls[j1],3*c);fflush(stdout);}
          }}
      }}
    free(memo);free(hd);free(hc);free(ld);free(lc);
  }
  fprintf(stderr,"done S in [%d,%d) found %ld\n",smin,smax,found);
}
