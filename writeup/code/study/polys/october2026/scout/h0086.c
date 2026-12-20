#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef uint32_t u32;
u32 *spf; 
static u64 mix(u64 p){p*=0x9E3779B97F4A7C15ULL;p^=p>>29;p*=0xBF58476D1CE4E5B9ULL;p^=p>>32;return p;}
typedef struct{u64 h;u32 a;} E;
int cmp(const void*x,const void*y){const E*a=x,*b=y; if(a->h<b->h)return -1; if(a->h>b->h)return 1; return a->a<b->a?-1:a->a>b->a;}
int ps(u32 n,u32*out){int k=0;while(n>1){u32 p=spf[n];out[k++]=p;while(n%p==0)n/=p;}return k;}
int main(int argc,char**argv){
  u32 N=atoi(argv[1]); int K=atoi(argv[2]);
  spf=calloc(N+K+2,4);
  for(u32 i=2;i<=N+K;i++) if(!spf[i]) for(u64 j=i;j<=N+K;j+=i) if(!spf[j]) spf[j]=i;
  E*e=malloc(sizeof(E)*(N+1)); u32 cnt=0;
  for(u32 a=2;a<=N;a++){
    u32 pr[200]; int np=0;
    for(int t=0;t<K;t++){u32 tmp[20];int k=ps(a+t,tmp);for(int q=0;q<k;q++){int dup=0;for(int r=0;r<np;r++)if(pr[r]==tmp[q]){dup=1;break;} if(!dup)pr[np++]=tmp[q];}}
    u64 h=0; for(int r=0;r<np;r++) h+=mix(pr[r]);
    e[cnt].h=h; e[cnt].a=a; cnt++;
  }
  qsort(e,cnt,sizeof(E),cmp);
  for(u32 i=0;i+1<cnt;i++){ u32 j=i+1; while(j<cnt&&e[j].h==e[i].h){ if(e[j].a>=e[i].a+K) printf("K=%d a=%u b=%u\n",K,e[i].a,e[j].a); j++; } }
}
