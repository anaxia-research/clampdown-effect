// Per-block sums for the Mertens product and Chebyshev theta.
// Block b covers [b*W, (b+1)*W). For each block store:
//  dS = sum_{p in block} -log(1-1/p)   (double-double)
//  dT = sum_{p in block} log p          (double-double)
//  D  = max_{p in block} [ (S(p)-S(a^-)) - m*(T(p)-T(a^-)) ],  m = 1/(e log e), e = block end
//  cnt = number of primes in block
#include <primesieve.hpp>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <thread>
#include <atomic>
#include <vector>
struct DD { double hi=0, lo=0; inline void add(double x){ double s=hi+x; double bp=s-hi; double e=(hi-(s-bp))+(x-bp); hi=s; lo+=e; } };
struct Rec { double sh, sl, th, tl, D; uint64_t cnt; };
int main(int argc,char**argv){
  uint64_t A=strtoull(argv[1],0,10), B=strtoull(argv[2],0,10); int logW=atoi(argv[3]); int nt=atoi(argv[4]); const char* out=argv[5];
  uint64_t W=1ULL<<logW; uint64_t b0=A>>logW, b1=(B+W-1)>>logW; uint64_t nb=b1-b0;
  std::vector<Rec> R(nb);
  uint64_t CH=std::max<uint64_t>(1, (1ULL<<32)>>logW); // blocks per chunk
  std::atomic<uint64_t> next(0);
  auto work=[&](){
    for(;;){ uint64_t c=next.fetch_add(CH); if(c>=nb) break; uint64_t ce=std::min(nb,c+CH);
      uint64_t lo=std::max<uint64_t>((b0+c)<<logW, 2), hi=(b0+ce)<<logW; // [lo,hi)
      primesieve::iterator it(lo, hi); uint64_t p=it.next_prime();
      for(uint64_t b=c;b<ce;b++){
        uint64_t be=(b0+b+1)<<logW; double e=(double)be; double m=1.0/(e*std::log(e));
        DD s,t; double ls=0, lt=0, D=-1e300; uint64_t n=0;
        while(p<be){
          double x; double pd=(double)p;
          if(p<100000000ULL) x=-std::log1p(-1.0/pd); else { double r=1.0/pd; x=r+r*r*(0.5+r/3.0); }
          double lp=std::log(pd);
          s.add(x); t.add(lp); ls+=x; lt+=lp; n++;
          double v=ls-m*lt; if(v>D) D=v;
          p=it.next_prime();
        }
        R[b]={s.hi,s.lo,t.hi,t.lo,D,n};
      }
    }
  };
  std::vector<std::thread> th; for(int i=0;i<nt;i++) th.emplace_back(work); for(auto&x:th) x.join();
  FILE*f=fopen(out,"wb"); fwrite(&b0,8,1,f); fwrite(&nb,8,1,f); uint64_t lw=logW; fwrite(&lw,8,1,f); fwrite(R.data(),sizeof(Rec),nb,f); fclose(f);
  return 0;
}
