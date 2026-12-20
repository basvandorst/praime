// segmented sieve to X: record gaps, gap histograms at checkpoints
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#define GMAX 400
int main(int argc,char**argv){
  uint64_t X=strtoull(argv[1],0,10); uint32_t R=(uint32_t)sqrt((double)X)+1;
  char*c=calloc(R+1,1); uint32_t*pr=malloc(4*(R/2+10)); int np=0;
  for(uint32_t i=2;i<=R;i++) if(!c[i]){ pr[np++]=i; for(uint64_t j=(uint64_t)i*i;j<=R;j+=i) c[j]=1; }
  uint64_t cp[64]; int ncp=0; for(uint64_t b=1000;b<=X;b*=10){ uint64_t m[3]={1,2,5}; for(int k=0;k<3;k++) if(b*m[k]<=X) cp[ncp++]=b*m[k]; }
  int ci=0; uint64_t hist[GMAX+1]; memset(hist,0,sizeof hist);
  FILE*fr=fopen("records.txt","w"), *fh=fopen("hist.txt","w");
  const uint64_t SEG=1<<22; uint8_t*s=malloc(SEG); uint64_t last=2, rec=0, cnt=1;
  for(uint64_t lo=3; lo<=X; lo+=SEG){
    uint64_t hi=lo+SEG; if(hi>X+1) hi=X+1; memset(s,0,hi-lo);
    for(int k=1;k<np;k++){ uint64_t p=pr[k]; if(p*p>=hi) break; uint64_t st=p*p; if(st<lo) st=((lo+p-1)/p)*p; if(!(st&1)) st+=p; for(uint64_t j=st;j<hi;j+=2*p) s[j-lo]=1; }
    uint64_t start=lo|1;
    for(uint64_t n=start;n<hi;n+=2){ if(s[n-lo]) continue;
      while(ci<ncp && n>cp[ci]){ fprintf(fh,"%llu %llu",(unsigned long long)cp[ci],(unsigned long long)cnt); for(int g=1;g<=GMAX;g++) if(hist[g]) fprintf(fh," %d:%llu",g,(unsigned long long)hist[g]); fprintf(fh,"\n"); fflush(fh); ci++; }
      uint64_t g=n-last; if(g<=GMAX) hist[g]++;
      if(g>rec){ rec=g; fprintf(fr,"%llu %llu\n",(unsigned long long)g,(unsigned long long)last); fflush(fr); }
      last=n; cnt++; }
  }
  while(ci<ncp){ fprintf(fh,"%llu %llu",(unsigned long long)cp[ci],(unsigned long long)cnt); for(int g=1;g<=GMAX;g++) if(hist[g]) fprintf(fh," %d:%llu",g,(unsigned long long)hist[g]); fprintf(fh,"\n"); ci++; }
  fclose(fr); fclose(fh); printf("done primes=%llu maxgap=%llu\n",(unsigned long long)cnt,(unsigned long long)rec);
}
