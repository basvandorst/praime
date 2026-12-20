/* zero-free vector count in an F_p-subspace: stdin: p N k then k rows of N ints */
#include <stdio.h>
#include <stdlib.h>
int main(){ int p,N,k; if(scanf("%d %d %d",&p,&N,&k)!=3) return 1;
  int *B=malloc(sizeof(int)*k*N); for(int i=0;i<k*N;i++) scanf("%d",&B[i]);
  int *v=calloc(N,sizeof(int)); int *c=calloc(k,sizeof(int)); long long cnt=0,tot=1; for(int i=0;i<k;i++) tot*=p;
  /* Gray-like enumeration: increment coefficient vector, update v incrementally */
  for(long long it=0;it<tot;it++){
    int ok=1; for(int x=0;x<N;x++) if(v[x]==0){ok=0;break;} cnt+=ok;
    /* increment c (odometer) and update v */
    for(int i=0;i<k;i++){ c[i]++; for(int x=0;x<N;x++){ v[x]+=B[i*N+x]; if(v[x]>=p) v[x]-=p; }
      if(c[i]<p) break; c[i]=0; /* wrapped: v already returned to original since p*B = 0 mod p */ }
  }
  printf("%lld %lld\n",cnt,tot); return 0; }
