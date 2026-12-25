// Erdos #826, constant 3: n with tau(n+k) <= 3k for all k>=1, for NMIN < n <= X.
// Lemma (n>=100): n+1=p prime and n+2 in {2q,4q,2q^2}, or n+1=p^2.
// Families 2q / 4q: wheel-30030 sieve on q and a*q-1 (a=2,4). Families p^2-1, 2q^2-2: direct.
// No Pollard rho: trial division to the cube root, then primality / square test.
// Usage: c826w X NMIN outdir [threads]     (one result file per wheel class: restartable)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powmod(u64 a,u64 e,u64 m){u64 r=1;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
// deterministic for n < 3.4e14 with these seven bases
static int mr(u64 n){u64 d=n-1;int s=__builtin_ctzll(d);d>>=s;static const u64 B[7]={2,3,5,7,11,13,17};
 for(int i=0;i<7;i++){u64 a=B[i]%n;if(!a)continue;u64 x=powmod(a,d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}
#define NPR 6000
static u64 PR[NPR],INV[NPR],LIM[NPR],CUBE[NPR]; static int NP;
static int MAXTAU; static u64 LIMIT;
// is tau(m) <= B ?
static inline int tau_le(u64 m,u64 B){
  if(B>=(u64)MAXTAU) return 1;
  u64 t=1; int z=__builtin_ctzll(m); if(z){t=z+1;m>>=z;}
  if(m==1) return t<=B; if(2*t>B) return 0;
  for(int i=0;;i++){ if(CUBE[i]>m) break;
    u64 q=m*INV[i]; if(q<=LIM[i]){int e=0;do{m=q;e++;q=m*INV[i];}while(q<=LIM[i]); t*=e+1; if(m==1) return t<=B; if(2*t>B) return 0;} }
  // m has at most two prime factors
  if(4*t<=B) return 1;
  u64 r=(u64)sqrt((double)m); while(r*r>m)r--; while((r+1)*(r+1)<=m)r++;
  if(r*r==m) return 3*t<=B;
  return mr(m);
}
static u64 KT;
static void maxdfs(u64 n,int idx,int emax,int t){ if(t>MAXTAU)MAXTAU=t; static const u64 P[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47};
  if(idx>=15)return; u64 v=n; for(int e=1;e<=emax;e++){ if(v>LIMIT/P[idx])break; v*=P[idx]; maxdfs(v,idx+1,e,t*(e+1)); } }
static const int ORD[]={4,3,6,8,5,10,12,7,9,14,16,11,18,20,13,15,17,19};
static inline int test(u64 n){ // n+1, n+2 already satisfy k=1,2
  for(int i=0;i<18;i++){int k=ORD[i]; if(!tau_le(n+k,3*(u64)k)) return 0;} return 1; }
static inline int tail(u64 n,int *kf){ for(u64 k=21;k<=KT;k++) if(!tau_le(n+k,3*k)){*kf=(int)k;return 0;} return 1; }
#define W 30030
#define SEG (1<<18)
static int isprime_any(u64 n){ if(n<2)return 0; for(u64 p=2;p<=17;p++){ if(n%p==0) return n==p; } return mr(n); }
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10), NMIN=strtoull(argv[2],0,10); const char*dir=argv[3]; int TH=argc>4?atoi(argv[4]):4;
  LIMIT=2*X; maxdfs(1,0,60,1); KT=(MAXTAU+2)/3;
  // trial primes
  {int lim=50000; char*c=calloc(lim+1,1); for(int i=3;i<=lim;i+=2){ if(!c[i]){PR[NP]=i; NP++; for(long j=(long)i*i;j<=lim;j+=2*i)c[j]=1;} } free(c);
   for(int i=0;i<NP;i++){u64 p=PR[i];u64 x=p;for(int j=0;j<6;j++)x*=2-p*x;INV[i]=x;LIM[i]=~0ULL/p;CUBE[i]=p*p*p;}}
  if((double)CUBE[NP-1] < 2.0*X){fprintf(stderr,"trial primes too small\n");return 1;}
  // sieving primes up to sqrt(X+2)
  u64 S=(u64)sqrtl((long double)X+2)+2; char*c=calloc(S+1,1); u64 nb=0; uint32_t*bp=malloc(sizeof(uint32_t)*(S/8+1000));
  for(u64 i=2;i<=S;i++){ if(!c[i]){ if(i>13) bp[nb++]=i; for(u64 j=i*i;j<=S;j+=i)c[j]=1; } } free(c);
  if(NMIN/4<=S){fprintf(stderr,"NMIN too small\n");return 1;}
  uint32_t*winv=malloc(4*nb); for(u64 i=0;i<nb;i++){u64 s=bp[i]; long long g=s,h=W%s,x0=0,x1=1; while(h){long long qq=g/h,t=g-qq*h;g=h;h=t;t=x0-qq*x1;x0=x1;x1=t;} winv[i]=(x0%(long long)s+s)%s;}
  fprintf(stderr,"X=%llu MAXTAU(<=2X)=%d KT=%llu sieve primes=%llu\n",(unsigned long long)X,MAXTAU,(unsigned long long)KT,(unsigned long long)nb);
  omp_set_num_threads(TH);
  for(int a=2;a<=4;a+=2){
    static int res[W]; int nr=0; const int sp[]={2,3,5,7,11,13};
    for(int r=0;r<W;r++){int ok=1;for(int i=0;i<6;i++){int p=sp[i]; if(r%p==0 || (a*r-1)%p==0 || (r==0)){ok=0;break;}} if(ok)res[nr++]=r;}
    u64 qlo=(NMIN+2)/a+1, qhi=(X+2)/a; int done=0;
    #pragma omp parallel for schedule(dynamic,1)
    for(int ci=0;ci<nr;ci++){
      int r=res[ci]; char fn[512],tmp[512]; snprintf(fn,sizeof fn,"%s/a%d_r%05d.txt",dir,a,r); snprintf(tmp,sizeof tmp,"%s.tmp",fn);
      FILE*f=fopen(fn,"r"); if(f){fclose(f);continue;}
      f=fopen(tmp,"w");
      u64 t0=qlo>(u64)r?(qlo-r+W-1)/W:0, t1=qhi>=(u64)r?(qhi-r)/W+1:0; // t in [t0,t1)
      uint32_t*o1=malloc(4*nb),*o2=malloc(4*nb); unsigned char*sv=malloc(SEG+8);
      for(u64 i=0;i<nb;i++){u64 s=bp[i]; u64 ainv=(a==2)?(s+1)/2:(u64)(((s+1)/2)*((s+1)/2))%s;
        u64 u1=(s - r%s)%s, u2=(ainv + s - r%s)%s; u64 x1=u1*(u64)winv[i]%s, x2=u2*(u64)winv[i]%s; u64 b=t0%s;
        o1[i]=(x1+s-b)%s; o2[i]=(x2+s-b)%s; }
      u64 pairs=0,surv=0,late=0;
      for(u64 lo=t0;lo<t1;lo+=SEG){ u64 len=t1-lo<SEG?t1-lo:SEG; memset(sv,1,SEG);

        for(u64 i=0;i<nb;i++){ uint32_t s=bp[i]; uint32_t x=o1[i],y=o2[i];
          for(;x<SEG;x+=s)sv[x]=0; for(;y<SEG;y+=s)sv[y]=0; o1[i]=x-SEG; o2[i]=y-SEG; }
        for(u64 j=len;j<len+8;j++) sv[j]=0;
        for(u64 j=0;j<len;j+=8){ u64 w; memcpy(&w,sv+j,8); while(w){ int b=__builtin_ctzll(w)>>3; w&=w-1; u64 q=r+(u64)W*(lo+j+b); u64 n=(u64)a*q-2;
            pairs++; if(!test(n)) continue; int kf; if(tail(n,&kf)){surv++;fprintf(f,"SURV %llu\n",(unsigned long long)n);} else {late++;fprintf(f,"LATEFAIL %llu %d\n",(unsigned long long)n,kf);} } }
      }
      fprintf(f,"DONE a=%d r=%d pairs=%llu surv=%llu late=%llu\n",a,r,(unsigned long long)pairs,(unsigned long long)surv,(unsigned long long)late); fclose(f); rename(tmp,fn);
      free(o1);free(o2);free(sv);
      #pragma omp critical
      { done++; if(done%50==0) fprintf(stderr,"a=%d %d/%d classes, %.0f s\n",a,done,nr,omp_get_wtime()); }
    }
  }
  // direct families
  { char fn[512]; snprintf(fn,sizeof fn,"%s/special.txt",dir); FILE*f=fopen(fn,"r"); if(f){fclose(f);return 0;}
    f=fopen(fn,"w"); u64 n1=0,n2=0,surv=0,late=0;
    u64 R=(u64)sqrtl((long double)X+2)+2;
    for(u64 p=3;p<=R;p+=2){ u64 n=p*p-1; if(n<=NMIN||n>X) continue; if(!isprime_any(p)) continue; n1++;
      int ok=1; for(int k=2;k<=20;k++) if(!tau_le(n+k,3*(u64)k)){ok=0;break;} if(!ok)continue; int kf; if(tail(n,&kf)){surv++;fprintf(f,"SURV %llu p2\n",(unsigned long long)n);} else {late++;fprintf(f,"LATEFAIL %llu %d\n",(unsigned long long)n,kf);} }
    for(u64 q=3;2*q*q-2<=X;q+=2){ u64 n=2*q*q-2; if(n<=NMIN) continue; if(!isprime_any(q)||!isprime_any(n+1)) continue; n2++;
      if(!test(n))continue; int kf; if(tail(n,&kf)){surv++;fprintf(f,"SURV %llu 2q2\n",(unsigned long long)n);} else {late++;fprintf(f,"LATEFAIL %llu %d\n",(unsigned long long)n,kf);} }
    fprintf(f,"DONE p2=%llu 2q2=%llu surv=%llu late=%llu\n",(unsigned long long)n1,(unsigned long long)n2,(unsigned long long)surv,(unsigned long long)late); fclose(f); }
  return 0;
}
