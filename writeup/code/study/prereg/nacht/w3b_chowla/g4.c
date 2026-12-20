#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 rng=88172645463325252ull; static u64 xr(){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static u64 spread(u64 g){ u64 r=0; for(int i=0;g;i++,g>>=1) if(g&1) r|=1ull<<(2*i); return r; }
int main(int argc,char**argv){
  int n=atoi(argv[1]); int K=atoi(argv[2]); u64 N=1ull<<n;
  signed char *mu=malloc(N); FILE *f=fopen(argv[3],"rb"); if(fread(mu,1,N,f)!=N) return 1; fclose(f); if(argc>4) for(u64 x=0;x<N;x++) if(mu[x]) mu[x]=(xr()&1)?1:-1;
  const char *names[4]={"sq,sq","sq,nonsq","nonsq,nonsq","sq,t*sq"};
  for(int type=0;type<4;type++){
    double s=0,s2=0,sn=0; int k=0;
    while(k<K){
      u64 a,b;
      u64 ga=xr()&((1ull<<((n+1)/2))-1), gb=xr()&((1ull<<((n+1)/2))-1);
      if(type==0){ a=spread(ga); b=spread(gb); }
      else if(type==1){ a=spread(ga); b=xr()&(N-1); }
      else if(type==2){ a=xr()&(N-1); b=xr()&(N-1); }
      else { a=spread(ga); b=spread(gb)<<1; }
      if(a>=N||b>=N||!a||!b||a==b) continue;
      long long G=0, n2=0;
      for(u64 x=0;x<N;x++){ int p=mu[x]*mu[x^a]*mu[x^b]*mu[x^a^b]; G+=p; n2+=(p!=0); }
      if(n2==0) continue; double z=G/sqrt((double)n2*4.0); if(k<3 && type==2) fprintf(stderr,"a=%llx b=%llx G=%lld n2=%lld\n",(unsigned long long)a,(unsigned long long)b,G,n2);
      s+=z; s2+=z*z; sn+=G; k++;
    }
    printf("n=%d %-12s K=%d mean z=%.4f (se %.4f) mean z^2=%.3f\n",n,names[type],K,s/K,sqrt((s2/K-(s/K)*(s/K))/K),s2/K);
  }
  return 0;
}
