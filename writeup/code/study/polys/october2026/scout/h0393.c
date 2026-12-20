#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128; typedef unsigned long long u64;
int main(int c,char**v){int N=atoi(v[1]);char*s=calloc(N+1,1);int*p=malloc(sizeof(int)*N),n=0;
for(int i=2;i<=N;i++){if(!s[i]){p[n++]=i;for(long j=(long)i*i;j<=N;j+=i)s[j]=1;}}
for(int i=0;i<n;i++){u128 S=0;for(int j=i;j<n;j++){u128 q=p[j];S+=q*q*q;if(j==i)continue;
 long double r=cbrtl((long double)S);u64 x=(u64)(r+0.5L);for(u64 y=x-1;y<=x+1;y++){u128 Y=(u128)y*y*y;if(Y==S)printf("%d..%d (%d terms) = %llu^3\n",p[i],p[j],j-i+1,(unsigned long long)y);}}}
}
