#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef long long ll;
typedef struct { ll key; int m, n; } T;
static int cmp(const void*a,const void*b){ ll x=((T*)a)->key,y=((T*)b)->key; return x<y?-1:x>y; }
static ll gcd(ll a,ll b){ while(b){ll t=a%b;a=b;b=t;} return a;}
static ll H;
static T *byh,*byo; static size_t cnt;
static size_t lower(T*arr,ll key){ size_t lo=0,hi=cnt; while(lo<hi){size_t mid=(lo+hi)/2; if(arr[mid].key<key) lo=mid+1; else hi=mid;} return lo; }
static int isprim(ll o,ll e,ll h){ if(o<=0||e<=0||h<=0) return 0; if(o*o+e*e!=h*h) return 0; if(e%2) return 0; return gcd(o,e)==1; }
static void check(ll o1,ll e1,ll h1,ll o2,ll e2,ll h2,ll o3,ll e3,ll h3){
  ll v[9]={o1,e1,h1,o2,e2,h2,o3,e3,h3};
  for(int i=0;i<9;i++) for(int j=i+1;j<9;j++){ if(v[i]==v[j]) return; if(v[j]<v[i]){ll t=v[i];v[i]=v[j];v[j]=t;} }
  ll c=v[4]; for(int i=0;i<4;i++) if(v[i]+v[8-i]!=2*c) return;
  ll d1=v[5]-c,d2=v[6]-c,d3=v[7]-c,d4=v[8]-c;
  if(d1+d2!=d3) return; if(d4-d3!=d1 && d4-d3!=d2) return;
  printf("FOUND c=%lld triples (%lld,%lld,%lld) (%lld,%lld,%lld) (%lld,%lld,%lld)\n",c,o1,e1,h1,o2,e2,h2,o3,e3,h3); fflush(stdout);
}
int main(int argc,char**argv){
  H=atoll(argv[1]); size_t cap=(size_t)(H*0.17)+1000; byh=malloc(cap*sizeof(T)); byo=malloc(cap*sizeof(T)); cnt=0;
  for(ll m=2;m*m<H;m++) for(ll n=(m%2)+1;n<m;n+=2){ ll h=m*m+n*n; if(h>H) break; if(gcd(m,n)!=1) continue; if(cnt>=cap){fprintf(stderr,"cap\n");return 1;} byh[cnt].key=h; byh[cnt].m=m; byh[cnt].n=n; byo[cnt].key=m*m-n*n; byo[cnt].m=m; byo[cnt].n=n; cnt++; }
  qsort(byh,cnt,sizeof(T),cmp); qsort(byo,cnt,sizeof(T),cmp);
  fprintf(stderr,"triples %zu\n",cnt);
  ll found=0;
  for(size_t i=0;i<cnt;i++){
    ll m2=byh[i].m,n2=byh[i].n,o2=m2*m2-n2*n2,e2=2*m2*n2,h2=m2*m2+n2*n2,c=e2;
    /* cycle A: h1 = 2c-o2, o3 = 2c-h2, h3 = 2c-o1 */
    ll h1=2*c-o2; if(h1>0){ for(size_t j=lower(byh,h1); j<cnt && byh[j].key==h1; j++){ ll m1=byh[j].m,n1=byh[j].n,o1=m1*m1-n1*n1,e1=2*m1*n1; ll o3=2*c-h2,e3=2*c-e1,h3=2*c-o1; if(isprim(o3,e3,h3)) {check(o1,e1,h1,o2,e2,h2,o3,e3,h3); found++;} } }
    /* cycle B: o1 = 2c-h2, h3 = 2c-o2, o3 = 2c-h1 */
    ll o1=2*c-h2; if(o1>0){ for(size_t j=lower(byo,o1); j<cnt && byo[j].key==o1; j++){ ll m1=byo[j].m,n1=byo[j].n,e1=2*m1*n1,h1=m1*m1+n1*n1; ll h3=2*c-o2,o3=2*c-h1,e3=2*c-e1; if(isprim(o3,e3,h3)) {check(o1,e1,h1,o2,e2,h2,o3,e3,h3); found++;} } }
  }
  fprintf(stderr,"done, symmetric 9-sets (pre-magic check) = %lld\n",found);
  return 0;
}
