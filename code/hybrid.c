#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
// Edge-flip annealing starting from a feasible edge list.
// Energy = -edges + A*full_squares. Tracks best feasible.
int n,N,E,S; int *eu,*ev,*eid,*sq,*esq,*x,*sqc;
unsigned long long rngs;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
 n=atoi(argv[1]); const char*in=argv[2]; double secs=atof(argv[3]);
 unsigned long long seed=strtoull(argv[4],0,10); double A=atof(argv[5]);
 double T0=argc>6?atof(argv[6]):0.8, T1=argc>7?atof(argv[7]):0.02;
 int cycles=argc>8?atoi(argv[8]):8; double pert=argc>9?atof(argv[9]):0.01;
 rngs=seed?seed:999;
 N=1<<n; E=n*(1<<(n-1)); S=(n*(n-1)/2)*(1<<(n-2));
 eu=malloc(E*4);ev=malloc(E*4);eid=malloc(N*n*4);
 int id=0;
 for(int v=0;v<N;v++)for(int d=0;d<n;d++){int u=v^(1<<d); if(v<u){eid[v*n+d]=id;eu[id]=v;ev[id]=u;id++;} else eid[v*n+d]=eid[u*n+d];}
 sq=malloc(S*4*4); esq=malloc(E*(n-1)*4); int *esqn=calloc(E,4); int si=0;
 for(int v=0;v<N;v++)for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
   if((v>>i&1)||(v>>j&1))continue;
   int a=v,b=v^(1<<i),c=v^(1<<j);
   int e[4]={eid[a*n+i],eid[c*n+i],eid[a*n+j],eid[b*n+j]};
   for(int k=0;k<4;k++){sq[si*4+k]=e[k];esq[e[k]*(n-1)+esqn[e[k]]++]=si;} si++;
 }
 x=calloc(E,4); FILE*f=fopen(in,"r"); if(!f){perror("open");return 1;}
 int a,b,edges=0;
 while(fscanf(f,"%d %d",&a,&b)==2){int d=__builtin_ctz(a^b);int e=eid[a*n+d]; if(!x[e]){x[e]=1;edges++;}}
 fclose(f);
 sqc=calloc(S,4); int full=0;
 for(int s=0;s<S;s++){int c=0;for(int k=0;k<4;k++)c+=x[sq[s*4+k]];sqc[s]=c;full+=c==4;}
 printf("start n=%d edges=%d full=%d A=%.2f\n",n,edges,full,A);fflush(stdout);
 int best=full?0:edges; int *bestx=malloc(E*4); memcpy(bestx,x,E*4);
 struct timespec t0;clock_gettime(CLOCK_MONOTONIC,&t0);
 long long iter=0; double lastfrac=0;
 while(1){
  struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);
  double el=(t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);
  if(el>secs)break;
  double cyc=secs/cycles, frac=fmod(el,cyc)/cyc;
  double T=T0*pow(T1/T0,frac);
  if(frac<lastfrac && best>0){
    memcpy(x,bestx,E*4); edges=best;
    for(int i=0;i<E*pert;i++){int e=rnd()%E;int dx=x[e]?-1:1;x[e]^=1;edges+=dx;}
    memset(sqc,0,S*4);full=0;
    for(int s=0;s<S;s++){int c=0;for(int k=0;k<4;k++)c+=x[sq[s*4+k]];sqc[s]=c;full+=c==4;}
  }
  lastfrac=frac;
  for(int batch=0;batch<200000;batch++){
    int e=rnd()%E; int dx=x[e]?-1:1; int dfull=0;
    for(int k=0;k<n-1;k++){int c=sqc[esq[e*(n-1)+k]]; if(dx>0&&c==3)dfull++; if(dx<0&&c==4)dfull--;}
    double dE=-dx+A*dfull;
    if(dE<=0||rndd()<exp(-dE/T)){
      x[e]^=1;edges+=dx;full+=dfull;
      for(int k=0;k<n-1;k++)sqc[esq[e*(n-1)+k]]+=dx;
      if(full==0&&edges>best){best=edges;memcpy(bestx,x,E*4);
        struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);
        printf("t=%.1f best=%d\n",(tt.tv_sec-t0.tv_sec)+1e-9*(tt.tv_nsec-t0.tv_nsec),best);fflush(stdout);}
    }
    iter++;
  }
 }
 printf("FINAL n=%d best=%d iter=%lld\n",n,best,iter);
 char fn[200];snprintf(fn,200,"hybrid_q%d_%d_%llu.edges",n,best,seed);f=fopen(fn,"w");
 for(int e=0;e<E;e++)if(bestx[e])fprintf(f,"%d %d\n",eu[e],ev[e]);fclose(f);
 printf("wrote %s\n",fn);
 return 0;
}
