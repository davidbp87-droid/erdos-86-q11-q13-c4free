#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
// Parallel tempering for odd-square (fully frustrated) spin glass on Q_n.
int n,N,E,R; int *eu,*ev,*J,*inc;
int **spin,**sat,*score; double *temp;
unsigned long long rngs;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
 n=atoi(argv[1]); double secs=atof(argv[2]); unsigned long long seed=strtoull(argv[3],0,10);
 R=argc>4?atoi(argv[4]):16;
 double Tlo=argc>5?atof(argv[5]):0.08, Thi=argc>6?atof(argv[6]):1.6;
 const char*initfile=argc>7?argv[7]:NULL;
 rngs=seed?seed:4242;
 N=1<<n; E=n*(1<<(n-1));
 eu=malloc(E*4);ev=malloc(E*4);J=malloc(E*4);inc=malloc(N*n*4);
 int id=0;
 for(int v=0;v<N;v++)for(int d=0;d<n;d++)if(!(v>>d&1)){
   int u=v^(1<<d);eu[id]=v;ev[id]=u;
   int par=0;for(int mu=0;mu<d;mu++)par+=(v>>mu)&1;
   J[id]=(par&1)?-1:1; inc[v*n+d]=id; inc[u*n+d]=id; id++;
 }
 spin=malloc(R*sizeof(int*));sat=malloc(R*sizeof(int*));score=malloc(R*4);temp=malloc(R*8);
 int *initspin=NULL;
 if(initfile){initspin=malloc(N*4);FILE*f=fopen(initfile,"r");if(!f){perror("init");return 1;}
   for(int v=0;v<N;v++)if(fscanf(f,"%d",&initspin[v])!=1){fprintf(stderr,"bad init\n");return 1;}fclose(f);}
 for(int r=0;r<R;r++){
   temp[r]=Tlo*pow(Thi/Tlo,(double)r/(R-1));
   spin[r]=malloc(N*4);sat[r]=malloc(E*4);
   for(int v=0;v<N;v++)spin[r][v]=initspin?initspin[v]:(rnd()&1?1:-1);
   if(initspin&&r>0)for(int i=0;i<N*r/(4*R);i++){int v=rnd()%N;spin[r][v]*=-1;}
   score[r]=0;for(int e=0;e<E;e++){sat[r][e]=(spin[r][eu[e]]*spin[r][ev[e]]==J[e]);score[r]+=sat[r][e];}
 }
 int best=0;int *bestspin=malloc(N*4);
 for(int r=0;r<R;r++)if(score[r]>best){best=score[r];memcpy(bestspin,spin[r],N*4);}
 printf("start n=%d R=%d best=%d T=%.3f..%.3f\n",n,R,best,Tlo,Thi);fflush(stdout);
 struct timespec t0;clock_gettime(CLOCK_MONOTONIC,&t0);
 long long sweeps=0;
 while(1){
  struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);
  double el=(t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);
  if(el>secs)break;
  for(int r=0;r<R;r++){
    for(int i=0;i<N;i++){
      int v=rnd()%N;int ds=0;
      for(int d=0;d<n;d++){int e=inc[v*n+d];ds+=sat[r][e]?-1:1;}
      if(ds>=0||rndd()<exp(ds/temp[r])){
        spin[r][v]*=-1;score[r]+=ds;
        for(int d=0;d<n;d++)sat[r][inc[v*n+d]]^=1;
        if(score[r]>best){best=score[r];memcpy(bestspin,spin[r],N*4);
          struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);
          printf("t=%.1f best=%d replica=%d T=%.3f\n",(tt.tv_sec-t0.tv_sec)+1e-9*(tt.tv_nsec-t0.tv_nsec),best,r,temp[r]);fflush(stdout);}
      }
    }
  }
  // replica swaps, alternating parity
  for(int r=(sweeps&1);r+1<R;r+=2){
    double db=(1.0/temp[r]-1.0/temp[r+1])*(score[r+1]-score[r]);
    // energy = -score; accept prob min(1,exp((beta_r-beta_{r+1})(E_r-E_{r+1})))
    // E_r-E_{r+1}=score[r+1]-score[r]
    if(db>=0||rndd()<exp(db)){
      int *ts=spin[r];spin[r]=spin[r+1];spin[r+1]=ts;
      int *ta=sat[r];sat[r]=sat[r+1];sat[r+1]=ta;
      int tc=score[r];score[r]=score[r+1];score[r+1]=tc;
    }
  }
  sweeps++;
 }
 printf("FINAL n=%d best=%d sweeps=%lld\n",n,best,sweeps);
 char fn[200];snprintf(fn,200,"ptspin_q%d_%d_%llu.txt",n,best,seed);FILE*f=fopen(fn,"w");
 for(int v=0;v<N;v++)fprintf(f,"%d\n",bestspin[v]);fclose(f);
 snprintf(fn,200,"pt_q%d_%d_%llu.edges",n,best,seed);f=fopen(fn,"w");
 for(int e=0;e<E;e++)if(bestspin[eu[e]]*bestspin[ev[e]]==J[e])fprintf(f,"%d %d\n",eu[e],ev[e]);fclose(f);
 printf("wrote %s\n",fn);
 return 0;
}
