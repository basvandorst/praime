#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
static uint8_t *comp; static uint8_t *isst;
int main(int argc,char**argv){
  u64 C=strtoull(argv[1],0,10); int kind=atoi(argv[2]); long s=kind==1?1:-1;
  u64 M=2*C, L=4*M+8;
  comp=calloc(L/16+2,1);
  for(u64 i=3;i*i<L;i+=2) if(!((comp[(i/2)>>3]>>((i/2)&7))&1)) for(u64 j=i*i;j<L;j+=2*i) comp[(j/2)>>3]|=1<<((j/2)&7);
  #define ISP(n) ((n)==2 || ((n)>2 && ((n)&1) && !((comp[((n)/2)>>3]>>(((n)/2)&7))&1)))
  isst=calloc(M/8+2,1);
  u64 *st=malloc(sizeof(u64)*(M/10+100)); u64 n=0;
  for(u64 p=2;p<=M;p++){ if(ISP(p)&&ISP(2*p+s)&&ISP(4*p+3*s)){isst[p>>3]|=1<<(p&7); st[n++]=p;} }
  fprintf(stderr,"starters<=%llu: %llu\n",(unsigned long long)M,(unsigned long long)n);
  u64 *D=malloc(sizeof(u64)*n);
  for(u64 i=0;i<n && st[i]<C;i++){
    u64 c=st[i]; u64 m=0;
    for(u64 j=0;j<i;j++){ u64 t=2*c-st[j]; if(t<=M && ((isst[t>>3]>>(t&7))&1)) D[m++]=c-st[j]; }
    if(m<4) continue;
    for(u64 a=0;a<m;a++) for(u64 b=0;b<m;b++){
      u64 x=D[a],y=D[b]; if(y>=x||x==2*y) continue;
      u64 u=x+y,v=x-y; if(u>=c) continue;
      int fu=0,fv=0;
      for(u64 k=0;k<m;k++){ if(D[k]==u)fu=1; if(D[k]==v)fv=1; }
      if(fu&&fv){ printf("kind %d center %llu x %llu y %llu\n",kind,(unsigned long long)c,(unsigned long long)x,(unsigned long long)y); return 0; }
    }
  }
  printf("none with center < %llu\n",(unsigned long long)C); return 0;
}
