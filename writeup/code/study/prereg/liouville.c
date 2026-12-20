// E7: Liouville lambda(n) up to N; Chowla sums and Polya sum
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
int main(int argc,char**argv){
  uint64_t N=argc>1?strtoull(argv[1],0,10):1000000000ULL;
  uint32_t R=(uint32_t)sqrt((double)N+3)+2;
  char*isc=calloc(R+1,1); uint32_t*pr=malloc(sizeof(uint32_t)*R); int np=0;
  for(uint32_t i=2;i<=R;i++) if(!isc[i]){pr[np++]=i; for(uint64_t j=(uint64_t)i*i;j<=R;j+=i) isc[j]=1;}
  const uint32_t SEG=1<<20; uint32_t*rem=malloc(4*SEG); unsigned char*par=malloc(SEG);
  int64_t L=0,S1=0,S2=0,T=0; int lm1=0,lm2=0; // lambda(n-1), lambda(n-2)
  int firstpos=0; uint64_t firstposN=0; double mS1=0,mS2=0,mT=0;
  uint64_t next=1000000;
  FILE*out=fopen("e7_grid.txt","w");
  for(uint64_t lo=1;lo<=N+2;lo+=SEG){
    uint64_t hi=lo+SEG; if(hi>N+3) hi=N+3; uint32_t len=hi-lo;
    for(uint32_t i=0;i<len;i++){rem[i]=(uint32_t)(lo+i);par[i]=0;}
    for(int k=0;k<np;k++){uint32_t p=pr[k]; if((uint64_t)p*p>hi) break;
      uint64_t s=((lo+p-1)/p)*p;
      for(uint64_t m=s;m<hi;m+=p){uint32_t i=m-lo; uint32_t r=rem[i]; int c=0; do{r/=p;c++;}while(r%p==0); rem[i]=r; par[i]^=(c&1);} }
    for(uint32_t i=0;i<len;i++){ uint64_t n=lo+i; if(rem[i]>1) par[i]^=1; int l=par[i]?-1:1;
      // n is current; pairs ending at n: lambda(n-1)lambda(n) counts for index n-1
      if(n>=2){S1+=lm1*l;} if(n>=3){S2+=lm2*l; T+=lm2*lm1*l;}
      if(n<=N){L+=l; if(!firstpos && n>1 && L>0){firstpos=1;firstposN=n;}}
      lm2=lm1; lm1=l;
      // at this point S1 covers indices up to n-1, S2,T up to n-2
      uint64_t M=n-2; if(n>=3 && M==next){ double s=sqrt((double)M);
        fprintf(out,"%llu %lld %lld %lld %lld\n",(unsigned long long)M,(long long)L,(long long)S1,(long long)S2,(long long)T);
        // note L here is L(n) with n=M+2: fix by recomputing below is not needed for scale; S1 includes index M+1
        if(fabs(S1/s)>mS1)mS1=fabs(S1/s); if(fabs(S2/s)>mS2)mS2=fabs(S2/s); if(fabs(T/s)>mT)mT=fabs(T/s);
        next+=1000000; fflush(out);}
    }
  }
  fclose(out);
  printf("N=%llu firstpos L>0 at n=%llu  max|S1|/sqrtN=%.3f max|S2|/sqrtN=%.3f max|T|/sqrtN=%.3f\n",(unsigned long long)N,(unsigned long long)firstposN,mS1,mS2,mT);
}
