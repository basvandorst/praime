#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static long p3[40];
static uint8_t *bm[40];
static int **irr[40]; static long nirr[40];
static void digits(long idx,int n,int *c){ for(int i=0;i<n;i++){ c[i]=idx%3; idx/=3; } }
int main(int argc,char**argv){
  int NMAX=atoi(argv[1]), K=7;
  p3[0]=1; for(int i=1;i<40;i++) p3[i]=p3[i-1]*3;
  for(int N=1;N<=NMAX;N++){
    long tot=p3[N]; bm[N]=calloc(tot,1);
    int g[40],h[40],f[80];
    for(int d=1; d<=N/2; d++) for(long gi=0; gi<nirr[d]; gi++){
      int *gc=irr[d][gi]; int e=N-d;
      for(long hi=0; hi<p3[e]; hi++){
        digits(hi,e,h); h[e]=1;
        for(int i=0;i<=N;i++) f[i]=0;
        for(int i=0;i<=d;i++){ if(!gc[i]) continue; for(int j=0;j<=e;j++) f[i+j]+=gc[i]*h[j]; }
        long idx=0; for(int i=N-1;i>=0;i--) idx=idx*3+(f[i]%3);
        bm[N][idx]=1;
      }
    }
    long cnt=0; for(long i=0;i<tot;i++) if(!bm[N][i]) cnt++;
    nirr[N]=0;
    if(N<=NMAX/2){ irr[N]=malloc(cnt*sizeof(int*)); for(long i=0;i<tot;i++) if(!bm[N][i]){ int *c=malloc((N+1)*sizeof(int)); digits(i,N,c); c[N]=1; irr[N][nirr[N]++]=c; } }
    int k=N<K?N:K; long ncls=p3[k]; long *cc=calloc(ncls,sizeof(long));
    for(long i=0;i<tot;i++) if(!bm[N][i]) cc[i%ncls]++;
    char fn[64]; snprintf(fn,64,"data/f3_%d.txt",N); FILE*o=fopen(fn,"w");
    fprintf(o,"%d %ld %d\n",N,cnt,k); for(long a=0;a<ncls;a++) fprintf(o,"%ld\n",cc[a]); fclose(o);
    printf("N %d I3 %ld\n",N,cnt); fflush(stdout);
    free(cc); free(bm[N]);
  }
  return 0;
}
