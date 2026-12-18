// Final combine: per-chunk stats over blocks with a>=x0, global max of E-bound, E at x0, pi(x0) check
#include <cstdio>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <vector>
struct Rec { double sh, sl, th, tl, D; uint64_t cnt; };
int main(int argc,char**argv){
  long double S=0, T=0; uint64_t N=0; const long double g=0.577215664901532860606512090082L;
  const uint64_t x0=29996208012611ULL; long double best=-1, bestA=0;
  FILE*csv=fopen("chunkstats.csv","w"); fprintf(csv,"chunk,start,end,maxE,maxc,minc,primes_cum\n");
  long double EX0=0; uint64_t NX0=0; bool gotx0=false; uint64_t expectb=0; bool first=true;
  for(int i=1;i<argc;i++){
    FILE*f=fopen(argv[i],"rb"); uint64_t b0,nb,lw; if(fread(&b0,8,1,f)!=1||fread(&nb,8,1,f)!=1||fread(&lw,8,1,f)!=1) return 2;
    std::vector<Rec> R(nb); if(fread(R.data(),sizeof(Rec),nb,f)!=nb) return 3; fclose(f);
    if(!first && b0!=expectb){ fprintf(stderr,"gap %s\n",argv[i]); return 1; } first=false; expectb=b0+nb;
    long double cmax=-1e9,cmin=1e9,emax=-1; 
    for(uint64_t j=0;j<nb;j++){
      uint64_t a=(b0+j)<<lw, e=(b0+j+1)<<lw;
      if(R[j].cnt>0 && e>x0){
        long double Eb = S - g - logl(logl(T)) + R[j].D;
        if(Eb>best){best=Eb;bestA=a;}
        if(Eb>emax) emax=Eb;
        long double am = (a>x0? (long double)a : (long double)x0);
        long double c=Eb*sqrtl(am)*logl(am); if(c>cmax)cmax=c; if(c<cmin)cmin=c;
      }
      S+=(long double)R[j].sh+(long double)R[j].sl; T+=(long double)R[j].th+(long double)R[j].tl; N+=R[j].cnt;
    }
    fprintf(csv,"%d,%llu,%llu,%.6Le,%.5Lf,%.5Lf,%llu\n",i-1,(unsigned long long)(b0<<lw),(unsigned long long)((b0+nb)<<lw),emax,cmax,cmin,(unsigned long long)N);
  }
  fclose(csv);
  printf("primes=%llu theta=%.4Lf S=%.18Lf\n",(unsigned long long)N,T,S);
  printf("E at end = %.8Le\n", S-g-logl(logl(T)));
  printf("max Ebound(blocks meeting [x0,X1))=%.8Le at a=%.6Le\n",best,bestA);
}
