#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc,char**argv){
 long X=atol(argv[1]); char*c=calloc(X+1,1); long n=0;
 for(long p=2;p*p<=X;p++) if(!c[p]) for(long q=p*p;q<=X;q+=p) c[q]=1;
 long *pos=malloc(sizeof(long)*X/2); double *v=malloc(sizeof(double)*X/2);
 for(long k=3;k<=X;k+=2){ double f=0; if(!c[k]) f=log((double)k); else { long m=k,p=0; for(long d=3;d*d<=m;d+=2) if(m%d==0){p=d;break;} if(p){ while(m%p==0)m/=p; if(m==1) f=log((double)p);} } if(f>0){pos[n]=k;v[n]=f*f;n++;} }
 long double bin[32]={0},tot=0;
 for(long i=0;i<n;i++) for(long j=i+1;j<n;j++){ long h=pos[j]-pos[i]; int b=(int)((double)h*32/X); if(b>31)b=31; long double t=(long double)v[i]*v[j]; bin[b]+=t; tot+=t; }
 printf("tot %.12Le\n",tot); for(int b=0;b<32;b++) printf("dbin %d %.12Le\n",b,bin[b]); return 0; }
