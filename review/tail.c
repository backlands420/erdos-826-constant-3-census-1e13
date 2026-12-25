// verify each listed n: tau(n+k)<=3k for k=1..K(n), plus rigorous tail k>K via tau(m)<=3.53 m^(1/3)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32;
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); u64 sq=3200000; // sqrt(1e13+...) =3162277.7
  char*isc=calloc(sq+1,1); u32*pr=malloc(4*(sq+1)); int np=0;
  for(u64 i=2;i<=sq;i++){ if(!isc[i]){pr[np++]=i; for(u64 j=i*i;j<=sq;j+=i)isc[j]=1;} }
  static u64 rem[200000]; static u32 tau[200000];
  u64 n; long total=0,bad=0; u64 maxK=0;
  while(fscanf(f,"%llu",(unsigned long long*)&n)==1){
    total++;
    // K: smallest K with 3.53*(n+k)^(1/3) <= 3k for all k>=K. function g(k)=3k-3.53(n+k)^(1/3) increasing for k>=1 when 3 > derivative (1.1767 (n+k)^(-2/3)) true.
    u64 K=1; while(3.0*K < 3.53*cbrt((double)(n+K))*1.0000001) K++;  // slow linear but K<=~30000
    K+=2; if(K>maxK)maxK=K;
    if(n+K>=sq*sq){printf("range!\n");return 1;}
    for(u64 k=1;k<=K;k++){rem[k]=n+k;tau[k]=1;}
    for(int pi=0;pi<np;pi++){ u64 p=pr[pi]; if(p*p>n+K)break;
      u64 r=(n+1)%p; u64 st=(r==0)?1:(p-r)+1; // k with (n+k)%p==0
      for(u64 k=st;k<=K;k+=p){ u64 x=rem[k]/p; int e=2; while(x%p==0){x/=p;e++;} rem[k]=x; tau[k]*=e; }
    }
    for(u64 k=1;k<=K;k++){ if(rem[k]>1)tau[k]*=2; if(tau[k]>3*k){bad++;printf("FAIL n=%llu k=%llu tau=%u\n",(unsigned long long)n,(unsigned long long)k,tau[k]);break;} }
  }
  printf("total=%ld bad=%ld maxK=%llu\n",total,bad,(unsigned long long)maxK);
}
