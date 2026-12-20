#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
 FILE*f=fopen(argv[1],"r"); long maxout=atol(argv[2]);
 int nq,k1,k2,ns1,ns2,sh; fscanf(f,"%d %d %d %d %d %d",&nq,&k1,&k2,&ns1,&ns2,&sh);
 int *q=malloc(nq*4); for(int j=0;j<nq;j++)fscanf(f,"%d",&q[j]);
 int *H=malloc(nq*4*4); for(int j=0;j<nq*4;j++)fscanf(f,"%d",&H[j]);
 int s1[10],s2[10]; for(int j=0;j<ns1;j++)fscanf(f,"%d",&s1[j]); for(int j=0;j<ns2;j++)fscanf(f,"%d",&s2[j]);
 int T[10]; for(int j=0;j<10;j++)fscanf(f,"%d",&T[j]);
 long NA=1,NB=1; for(int j=0;j<k1;j++)NA*=ns1; for(int j=0;j<k2;j++)NB*=ns2;
 uint16_t *A=malloc(NA*nq*4*2), *B=malloc(NB*nq*4*2);
 for(long a=0;a<NA;a++){int dig[32];long t=a;for(int j=0;j<k1;j++){dig[j]=s1[t%ns1];t/=ns1;}
  for(int i=0;i<4;i++)for(int jq=0;jq<nq;jq++){long r=0,pw=1;int Q=q[jq];for(int j=0;j<k2+sh;j++)pw=pw*10%Q;
   for(int j=0;j<k1;j++){int d=dig[j];for(int u=0;u<i;u++)d=T[d];r=(r+d*pw)%Q;pw=pw*10%Q;}
   A[(a*4+i)*nq+jq]=r;}}
 for(long b=0;b<NB;b++){int dig[32];long t=b;for(int j=0;j<k2;j++){dig[j]=s2[t%ns2];t/=ns2;}
  for(int i=0;i<4;i++)for(int jq=0;jq<nq;jq++){long r=0,pw=1;int Q=q[jq];
   for(int j=0;j<sh;j++)pw=pw*10%Q; for(int j=0;j<k2;j++){int d=dig[j];for(int u=0;u<i;u++)d=T[d];r=(r+d*pw)%Q;pw=pw*10%Q;}
   B[(b*4+i)*nq+jq]=r;}}
 long out=0;
 for(long a=0;a<NA;a++){uint16_t*Aa=A+a*4*nq;
  for(long b=0;b<NB;b++){uint16_t*Bb=B+b*4*nq;int ok=1;
   for(int jq=0;jq<nq&&ok;jq++){int Q=q[jq];for(int i=0;i<4;i++){int r=H[i*nq+jq]+Aa[i*nq+jq]+Bb[i*nq+jq];r%=Q;if(r==0){ok=0;break;}}}
   if(ok){printf("%ld %ld\n",a,b);if(++out>=maxout)return 0;}}}
 return 0;}
