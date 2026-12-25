// Re-check of listed n by a different method: full factorisation of the window [n+1,n+KT] by sieving.
// usage: winchk mode file   (mode S: tau(n+k)<=3k for all k<=KT; mode L: line "LATEFAIL n k": first failure is at k)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
#define KT 4096
int main(int argc,char**argv){
  int mode=argv[1][0]; FILE*f=fopen(argv[2],"r"); u64 lim=3300000; char*c=calloc(lim+1,1); u64*P=malloc(8*lim/4); int np=0;
  for(u64 i=2;i<=lim;i++) if(!c[i]){P[np++]=i; for(u64 j=i*i;j<=lim;j+=i)c[j]=1;}
  static u64 rem[KT+1]; static unsigned t[KT+1]; char line[128]; long good=0,bad=0; u64 big=0;
  while(fgets(line,sizeof line,f)){
    unsigned long long n; int kk=0;
    if(mode=='S'){ if(sscanf(line,"%llu",&n)!=1) continue; } else { if(sscanf(line,"LATEFAIL %llu %d",&n,&kk)!=2) continue; }
    int len = mode=='S'? KT : kk;
    if((u64)P[np-1]*P[np-1] <= n+len){fprintf(stderr,"primes too small\n");return 1;}
    for(int k=1;k<=len;k++){rem[k]=n+k;t[k]=1;}
    for(int j=0;j<np;j++){u64 p=P[j]; if(p*p>n+len)break; for(u64 k=p-n%p;k<=(u64)len;k+=p){int e=0; while(rem[k]%p==0){rem[k]/=p;e++;} t[k]*=e+1;}}
    int first=0; for(int k=1;k<=len;k++){ unsigned tt=t[k]*(rem[k]>1?2:1); if(tt>big)big=tt; if(tt>3u*k){first=k;break;} }
    if(mode=='S'? first==0 : first==kk) good++; else {bad++; printf("BAD %llu first=%d\n",n,first);}
  }
  printf("checked ok=%ld bad=%ld max_tau_seen=%llu\n",good,bad,(unsigned long long)big); return 0; }
