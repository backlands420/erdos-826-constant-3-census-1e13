// brute force: all n in [A,B): survivors of tau(n+k)<=3k for all k>=1 (tail handled via K cutoff proof elsewhere, here check via full window with LA)
// method: tau sieve; n killed iff exists m>n with m-n < tau(m)/3 i.e. 3(m-n) < tau(m)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef uint32_t u32;
#define S (1<<18)
#define LA 8192
int main(int argc,char**argv){
  u64 A=strtoull(argv[1],0,10),B=strtoull(argv[2],0,10); const char*out=argv[3];
  u64 top=B+LA+10; u32 sq=1; while((u64)sq*sq<=top) sq++;
  char*isc=calloc(sq+1,1); u32*pr=malloc(sizeof(u32)*(sq+1)); int np=0;
  for(u32 i=2;i<=sq;i++){ if(!isc[i]){pr[np++]=i; for(u64 j=(u64)i*i;j<=sq;j+=i)isc[j]=1;} }
  static u64 rem[S+LA+2]; static uint16_t tau[S+LA+2]; 
  FILE*fo=fopen(out,"w"); u64 cnt=0; int maxff=0; u64 maxffn=0; u64 hist_over=0;
  u64 carry_reach=~0ULL; // suffix-min of reach over m beyond current segment end (we process seg right-to-left within seg; segments left to right, so we need lookahead computed in same seg array)
  for(u64 L=A;L<B;L+=S){
    u64 len = (B-L<S)?(B-L):S; u64 tot=len+LA; // numbers m in [L+1, L+len+LA]; index i=m-L-1.. use idx = m-L, m from L..L+tot
    u64 base=L; // idx i <-> m=L+i
    for(u64 i=0;i<=tot;i++){rem[i]=base+i; tau[i]=1;}
    for(int pi=0;pi<np;pi++){ u64 p=pr[pi]; if(p*p>base+tot)break;
      u64 st=(base%p)? p-(base%p):0;
      for(u64 i=st;i<=tot;i+=p){ u64 r=rem[i]/p; int e=2; while(r%p==0){r/=p;e++;} rem[i]=r; tau[i]*=e; }
    }
    for(u64 i=0;i<=tot;i++){ if(rem[i]>1 && base+i>1) tau[i]*=2; }
    if(base==0) {tau[0]=0;}
    // suffix min of reach
    // reach(m)=m-ceil(tau/3)+1 ; n killed iff exists m>n: reach(m)<=n
    u64 sm=~0ULL;
    // need to ensure lookahead region beyond tot can't kill n<L+len: m>L+len+LA needs tau>=3*LA -> impossible for tau<=~1e4 <3*8192
    for(u64 ii=tot; ii>=1; ii--){
      u64 m=base+ii; u64 t=tau[ii]; u64 reach = m; if(t>3){ u64 c=(t+2)/3; reach = m-c+1; if(reach<1) reach=1; } 
      // n=m-1 .. kill check done for n = base+ii-1 -> after including m
      if(reach<sm) sm=reach;
      u64 n=m-1;
      if(n>=base && n<base+len && n>=1 && n>=A){
        if(sm>n){ // survives
          fprintf(fo,"%llu\n",(unsigned long long)n); cnt++;
        } else {
          // first failure check for those passing k<=20
          int ok=1; for(int k=1;k<=20;k++){ if(tau[n-base+k]>3*k){ok=0;break;} }
          if(ok){ int k=21; while(k<LA-1 && tau[n-base+k]<=3*k) k++; if(k>=LA-1) hist_over++; if(k>maxff){maxff=k;maxffn=n;} }
        }
      }
      if(ii==1)break;
    }
  }
  fclose(fo); printf("A=%llu B=%llu count=%llu maxff=%d at n=%llu over=%llu\n",(unsigned long long)A,(unsigned long long)B,(unsigned long long)cnt,maxff,(unsigned long long)maxffn,(unsigned long long)hist_over);
}
