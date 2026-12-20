#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define NMAX 64
int main(int argc,char**argv){
 uint64_t P=atoll(argv[1]);
 char *c=calloc(P+1,1); uint64_t first[NMAX+1]; memset(first,0,sizeof first);
 for(uint64_t i=2;i*i<=P;i++) if(!c[i]) for(uint64_t j=i*i;j<=P;j+=i) c[j]=1;
 for(uint64_t p=3;p<=P;p+=2){ if(c[p]) continue;
   uint64_t inv2=(p+1)/2; uint64_t a=3%p;
   for(int n=4;n<=NMAX;n++){ uint64_t h=(a+3)%p*inv2%p; a=(h*h%p+p-2)%p; if(a==0 && !first[n]) first[n]=p; }
 }
 for(int n=4;n<=NMAX;n++) printf("%d:%llu ",n,(unsigned long long)first[n]); printf("\n");
}
