#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static int c64(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b;return x<y?-1:x>y;}
int main(int argc,char**argv){uint64_t X=atoll(argv[1]);int k=atoi(argv[2]);
 uint8_t*bs=calloc(X/16+2,1);
 for(uint64_t i=3;i*i<=X;i+=2)if(!(bs[i>>4]&(1<<((i>>1)&7))))for(uint64_t j=i*i;j<=X;j+=2*i)bs[j>>4]|=1<<((j>>1)&7);
 uint64_t N=0;for(uint64_t i=3;i<=X;i+=2)if(!(bs[i>>4]&(1<<((i>>1)&7))))N++;
 uint32_t*P=malloc(4*(N+1));N=0;P[N++]=2;for(uint64_t i=3;i<=X;i+=2)if(!(bs[i>>4]&(1<<((i>>1)&7))))P[N++]=i;free(bs);
 uint64_t M=N-k;
 #define KEY(s,neg) ({uint64_t key=0,w=1;for(int i=1;i<k;i++){uint64_t p=P[i],r=P[(s)+i]%p;if(neg)r=(p-r)%p;key+=r*w;w*=p;}key;})

 uint64_t*S=malloc(8*M);for(uint64_t s=0;s<M;s++)S[s]=KEY(s,0);qsort(S,M,8,c64);
 long hits=0;
 for(uint64_t s=k;s<M;s++){uint64_t nk=KEY(s,1);
  uint64_t lo=0,hi=M;while(lo<hi){uint64_t m=(lo+hi)/2;if(S[m]<nk)lo=m+1;else hi=m;}
  if(lo<M&&S[lo]==nk){for(uint64_t t=s+k;t<M;t++)if(KEY(t,0)==nk){
     int ok=1;for(int i=0;i<k;i++)if((P[s+i]+(uint64_t)P[t+i])%P[i]){ok=0;break;}
     if(ok){hits++;printf("k=%d A=%u B=%u\n",k,P[s],P[t]);fflush(stdout);}}}
 }
 fprintf(stderr,"N=%lu hits=%ld\n",N,hits);return 0;}
