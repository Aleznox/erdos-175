// Erdős #175 census: f(n) = max prime exponent in binom(2n,n), 5<=n<=N, f(n)<=6.
// v2 = popcount(n) (Kummer), so only popcount<=6 candidates.
// v_p = number of carries adding n+n in base p (Kummer).
// If v_p>=t>=2 then highest carry position i>=t-1 has digit >=(p-1)/2,
// hence (p-1)*p^(t-1) <= 2n. This bounds primes to check per threshold.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
typedef unsigned long long u64;
static int primes[3200000]; static int nprimes;
static void sieve(int lim){
  char *comp=calloc(lim+1,1);
  for(int i=2;i<=lim;i++) if(!comp[i]){ primes[nprimes++]=i; if((long long)i*i<=lim) for(int j=i*i;j<=lim;j+=i) comp[j]=1; }
  free(comp);
}
// return 1 if v_p(n) >= t (t>=2), early exit
static inline int vp_ge(u64 n,int p,int t){
  int carries=0, c=0; u64 x=n;
  while(x){
    int d=(int)(x%(u64)p); x/=(u64)p;
    if(2*d+c>=p){ if(++carries>=t) return 1; c=1; } else c=0;
  }
  return 0;
}
static int CAP=6; static FILE *listf=0;
static inline int vp3_ge(u64 n,int t){
  int carries=0,c=0; u64 x=n;
  while(x){ int d=(int)(x%3); x/=3; if(2*d+c>=3){ if(++carries>=t) return 1; c=1;} else c=0; }
  return 0;
}
// exact f if f<=6, else return 7 (meaning >=7)
static inline int f_capped(u64 n,int k){
  if(vp3_ge(n,CAP+1)) return CAP+1;
  // exclude v_p>=7 for p>=5 with (p-1)p^6<=2n
  for(int i=2;i<nprimes;i++){ int p=primes[i];
    __int128 pw=1; for(int e=0;e<CAP;e++) pw*=p;
    if((__int128)(p-1)*pw>2*(__int128)n) break;
    if(vp_ge(n,p,CAP+1)) return CAP+1;
  }
  // exact value: largest t in (k,6] with some v_p>=t
  for(int t=CAP;t>k;t--){
    for(int i=1;i<nprimes;i++){ int p=primes[i];
      __int128 pw=1; for(int e=0;e<t-1;e++) pw*=p;
      if((__int128)(p-1)*pw>2*(__int128)n) break;
      if(vp_ge(n,p,t)) return t;
    }
  }
  return k;
}
static u64 splitmix(u64 x){ x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31); }

int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10); if(argc>2) CAP=atoi(argv[2]);
  if(argc>3){ listf=fopen(argv[3],"w"); if(!listf){perror("list");return 1;} }
  if((__int128)49999999*50000000<=2*(__int128)N){ fprintf(stderr,"N too large for prime sieve bound\n"); return 1; }
  int maxbit=0; while((1ULL<<(maxbit+1))<=N) maxbit++;
  sieve(50000000); // enough for t=2,k=1 scan: p^2 approx <=2N<=2e15 -> p<=4.5e7
  long long counts[8]={0}; u64 largest[8]={0};
  u64 hash=0; long long total=0;
  int bestf=100; u64 bestn=0; long double bestratio=1e30L;
  // parallel over (k, highest bit h): choose k-1 bits below h
  #pragma omp parallel
  {
    long long lc[8]={0}; u64 ll[8]={0}; u64 lh=0; long long lt=0;
    int bf=100; u64 bn=0; long double br=1e30L;
    #pragma omp for schedule(dynamic,1)
    for(int task=0;task<CAP*(maxbit+1);task++){
      int k=task/(maxbit+1)+1, h=task%(maxbit+1);
      if(h<k-1) continue;
      // Gosper over masks of k-1 bits within h bits
      u64 mask = (k==1)?0:((1ULL<<(k-1))-1);
      u64 limit = 1ULL<<h;
      while(1){
        u64 n = mask | (1ULL<<h);
        if(n>=5 && n<=N){
          int f=f_capped(n,k);
          if(f<=CAP){
            lc[f]++; lt++; if(n>ll[f]) ll[f]=n;
            lh += splitmix(n*8+(u64)f);
            if(listf && f<=5){
              #pragma omp critical(listout)
              fprintf(listf,"%llu %d\n",(unsigned long long)n,f);
            }
            long double r=(long double)f/logl((long double)n);
            if(r<br){ br=r; bf=f; bn=n; }
          }
        }
        if(k==1) break;
        u64 c=mask & (~mask+1ULL); u64 r=mask+c;
        if(r==0) break;
        mask = (((r^mask)>>2)/c) | r;
        if(mask>=limit) break;
      }
    }
    #pragma omp critical
    {
      for(int f=1;f<=CAP;f++){ counts[f]+=lc[f]; if(ll[f]>largest[f]) largest[f]=ll[f]; }
      hash+=lh; total+=lt;
      if(br<bestratio){ bestratio=br; bestf=bf; bestn=bn; }
    }
  }
  printf("N=%llu\n",(unsigned long long)N);
  for(int f=1;f<=CAP;f++) printf("f=%d count=%lld largest=%llu\n",f,counts[f],(unsigned long long)largest[f]);
  printf("total=%lld hash=%016llx\n",total,(unsigned long long)hash);
  printf("min_ratio f=%d n=%llu ratio=%.12Lf\n",bestf,(unsigned long long)bestn,bestratio);
  return 0;
}
