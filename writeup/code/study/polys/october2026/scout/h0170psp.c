#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
int main(int c,char**v){u64 X=atoll(v[1]);char*comp=calloc(X+1,1);
 for(u64 i=2;i*i<=X;i++)if(!comp[i])for(u64 j=i*i;j<=X;j+=i)comp[j]=1;
 for(u64 n=3;n<=X;n+=2){if(!comp[n])continue;u64 r=1,b=2,e=n-1;while(e){if(e&1)r=r*b%n;b=b*b%n;e>>=1;}if(r==1)printf("%llu\n",n);}
 return 0;}
