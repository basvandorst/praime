#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int D; static unsigned P;
static unsigned mulm(unsigned a,unsigned b){unsigned r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a>>D&1)a^=P;}return r;}
static int irred(unsigned f,int d){unsigned x=2;for(int i=0;i<d;i++){unsigned y=0;}
  for(unsigned g=2;g<(1u<<(d/2+1));g++){int dg=31-__builtin_clz(g);if(dg<1||2*dg>d)continue;unsigned a=f;while(a&&31-__builtin_clz(a)>=dg)a^=g<<(31-__builtin_clz(a)-dg);if(!a)return 0;}return 1;}
int main(int argc,char**argv){int dmax=atoi(argv[1]);long nP=0,nk=0,bad=0;
 for(D=2;D<=dmax;D++){unsigned Q=1u<<D;unsigned *pw=malloc(sizeof(unsigned)*Q*Q);
  for(P=Q|1;P<2*Q;P+=2){if(!irred(P,D))continue;nP++;
   for(unsigned x=0;x<Q;x++){unsigned y=1;for(unsigned k=0;k<Q-1;k++){pw[(size_t)x*Q+k]=y;y=mulm(y,x);}}
   unsigned conj[32];conj[0]=2;for(int e=1;e<D;e++)conj[e]=mulm(conj[e-1],conj[e-1]);
   unsigned *S=calloc((size_t)D*Q,sizeof(unsigned));
   unsigned thn=1;
   for(int n=0;n<D;n++){
     for(unsigned a=0;a<(1u<<n);a++){unsigned x=thn^a;
       for(unsigned k=1;k<Q-1;k++)S[(size_t)n*Q+k]^=pw[(size_t)x*Q+k];}
     thn=mulm(thn,2);}
   for(unsigned k=1;k<Q-1;k++){nk++;int s=__builtin_popcount(k);
     for(int n=s+1;n<D;n++)if(S[(size_t)n*Q+k]){bad++;printf("nonzero above s: P=%u k=%u n=%d\n",P,k,n);}
     unsigned v=1;int E[32],m=0;for(int e=0;e<D;e++)if(k>>e&1)E[m++]=e;
     for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)v=mulm(v,conj[E[i]]^conj[E[j]]);
     if(S[(size_t)s*Q+k]!=v||v==0){bad++;printf("vandermonde fail P=%u k=%u\n",P,k);}
   }
   free(S);}
  free(pw);printf("d=%d done cumulative primes=%ld chars=%ld bad=%ld\n",D,nP,nk,bad);fflush(stdout);}
 return 0;}
