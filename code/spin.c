#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
int n,N,E; int *eu,*ev,*J; int *inc; // N x n edge ids
int *spin; int *sat;
unsigned long long rngs;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
 n=atoi(argv[1]); double secs=atof(argv[2]); unsigned long long seed=strtoull(argv[3],0,10);
 double T0=argc>4?atof(argv[4]):2.5, T1=argc>5?atof(argv[5]):0.05;
 int cycles=argc>6?atoi(argv[6]):6; double pert=argc>7?atof(argv[7]):0.05;
 rngs=seed?seed:12345;
 N=1<<n; E=n*(1<<(n-1));
 eu=malloc(E*4);ev=malloc(E*4);J=malloc(E*4);inc=malloc(N*n*4);
 int id=0;
 for(int v=0;v<N;v++)for(int d=0;d<n;d++)if(!(v&(1<<d))){
   int u=v^(1<<d); eu[id]=v;ev[id]=u;
   int par=0; for(int mu=0;mu<d;mu++)par+= (v>>mu)&1;
   J[id]=(par&1)?-1:1;
   inc[v*n+d]=id; inc[u*n+d]=id; id++;
 }
 spin=malloc(N*4); sat=malloc(E*4);
 for(int v=0;v<N;v++)spin[v]=rnd()&1?1:-1;
 int score=0; for(int e=0;e<E;e++){sat[e]=(spin[eu[e]]*spin[ev[e]]==J[e]);score+=sat[e];}
 int best=score; int *bestspin=malloc(N*4); memcpy(bestspin,spin,N*4);
 struct timespec t0;clock_gettime(CLOCK_MONOTONIC,&t0);
 long long iter=0; double lastfrac=0; int restarts=0;
 while(1){
  struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);
  double el=(t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);
  if(el>secs)break;
  double cyc=secs/cycles; double frac=fmod(el,cyc)/cyc;
  double T=T0*pow(T1/T0,frac);
  if(frac<lastfrac){restarts++;
    memcpy(spin,bestspin,N*4);
    for(int i=0;i<N*pert;i++){int v=rnd()%N;spin[v]*=-1;}
    score=0;for(int e=0;e<E;e++){sat[e]=(spin[eu[e]]*spin[ev[e]]==J[e]);score+=sat[e];}
  }
  lastfrac=frac;
  for(int batch=0;batch<100000;batch++){
    int v=rnd()%N; int dscore=0;
    for(int d=0;d<n;d++){int e=inc[v*n+d]; dscore+= sat[e]?-1:1;}
    if(dscore>=0||rndd()<exp(dscore/T)){
      spin[v]*=-1; score+=dscore;
      for(int d=0;d<n;d++){int e=inc[v*n+d];sat[e]^=1;}
      if(score>best){best=score;memcpy(bestspin,spin,N*4);
        struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);
        printf("t=%.1f best=%d\n",(tt.tv_sec-t0.tv_sec)+1e-9*(tt.tv_nsec-t0.tv_nsec),best);fflush(stdout);}
    }
    iter++;
  }
 }
 printf("FINAL n=%d best=%d iter=%lld restarts=%d\n",n,best,iter,restarts);
 char fn[160];snprintf(fn,160,"spin_q%d_%d_%llu.txt",n,best,seed);FILE*f=fopen(fn,"w");
 for(int v=0;v<N;v++)fprintf(f,"%d\n",bestspin[v]);fclose(f);
 snprintf(fn,160,"bestspin_q%d_%d_%llu.edges",n,best,seed);f=fopen(fn,"w");
 for(int e=0;e<E;e++)if(bestspin[eu[e]]*bestspin[ev[e]]==J[e])fprintf(f,"%d %d\n",eu[e],ev[e]);fclose(f);
 printf("wrote spin/edges\n");
 return 0;
}
