// S, theta, pi from A (with given offsets) to x0 inclusive, print E(x0)
#include <primesieve.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
struct DD { double hi=0, lo=0; inline void add(double x){ double s=hi+x; double bp=s-hi; double e=(hi-(s-bp))+(x-bp); hi=s; lo+=e; } };
int main(int argc,char**argv){
  uint64_t A=strtoull(argv[1],0,10), B=strtoull(argv[2],0,10); long double S0=strtold(argv[3],0), T0=strtold(argv[4],0); unsigned long long N0=strtoull(argv[5],0,10);
  primesieve::iterator it(A,B); uint64_t p; DD s,t; unsigned long long n=0;
  while((p=it.next_prime())<=B){ double pd=p; double r=1.0/pd; s.add(r+r*r*(0.5+r/3.0)); t.add(std::log(pd)); n++; }
  long double S=S0+(long double)s.hi+s.lo, T=T0+(long double)t.hi+t.lo;
  printf("pi=%llu theta=%.4Lf S=%.18Lf E=%.10Le\n",N0+n,T,S,S-0.577215664901532860606512090082L-logl(logl(T)));
}
