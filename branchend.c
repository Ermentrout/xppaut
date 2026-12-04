/*
  branchend.c -- where a branch of periodic orbits ends with its period still growing.

  A period that grows without bound means the orbits are spending more and more of their time close to something
  that is not moving.  It can be a saddle (the orbits are approaching a HOMOCLINIC orbit), or a saddle-node: the
  orbits then pass a fold of equilibria, or the ghost of one just beyond it, and this is a SNIC (a saddle-node on an
  invariant circle).  The rule follows XPP Studio: look at the last orbit, find where it moves most slowly, and see
  what is there.

     1. a fold of equilibria in the same parameter, close in parameter and in state to the slow point  -> SNIC
     2. no equilibrium there, and the orbit all but stops (the "ghost" of a saddle-node)                -> SNIC
     3. an equilibrium there with an eigenvalue close to zero                                           -> SNIC
     4. otherwise a saddle with exactly one real unstable direction (or one real stable direction),
        which the orbit comes close to                                                                  -> homoclinic

  A homoclinic candidate is offered to the Homoclinic run of AUTO: its saddle is loaded as the left and right fixed
  point and the dimensions of its stable and unstable manifolds are set.  The last orbit is read from AUTO's own
  solution file, so this is only possible for orbits whose label is in that file (the last point of a run always is).
*/
#include "branchend.h"
#include "codim2.h"
#include "auto_nox.h"
#include "ggets.h"
#include "stdfix.h"
#include "struct.h"
#include "xpplim.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern DIAGRAM *bifd;
extern BIFUR Auto;
extern int NODE,NAutoPar,AutoPar[8],Auto_index_to_array[8],DelayFlag;
extern double constants[];
extern int (*rhs)();
extern char this_auto_file[];
extern char upar_names[MAXPAR][11];
extern char uvar_names[MAXODE][12];
void eigen(int n,double *a,double *ev,double *work,int *ierr);
void evaluate_derived(void);
void redo_all_fun_tables(void);
void auto_prefill_homoclinic(const double *x,int nu,int ns);
int codim2_record_end(int type,int icp1,const double *par,const double *u,int n,double per,
		      int ibr,int lab,int nu,int ns,int rev,const char *note);

#define BE_SNIC_LP 1
#define BE_SNIC_GHOST 2
#define BE_SNIC_EIG 3
#define BE_HOM 4

typedef struct {
  int ibr,lab,kind;
  char note[16];
} BENOTE;
static BENOTE *notes=NULL;
static int nnotes=0,capnotes=0;

typedef struct {
  int ibr,lab;
  double per;
} BESEEN;
static BESEEN *seen=NULL;
static int nseen=0,capseen=0;

void branch_end_clear(void)
{
  free(notes);notes=NULL;nnotes=capnotes=0;
  free(seen);seen=NULL;nseen=capseen=0;
}

const char *branch_end_note(int lab)
{
  int i;
  if(lab<=0)return NULL;
  for(i=0;i<nnotes;i++)
    if(notes[i].lab==lab)return notes[i].note;
  return NULL;
}

static void add_note(int ibr,int lab,const char *s)
{
  if(nnotes>=capnotes){
    int nc=capnotes?2*capnotes:16;
    BENOTE *nn=(BENOTE *)realloc(notes,sizeof(BENOTE)*(size_t)nc);
    if(!nn)return;
    notes=nn;capnotes=nc;
  }
  notes[nnotes].ibr=ibr;
  notes[nnotes].lab=lab;
  strncpy(notes[nnotes].note,s,15);
  notes[nnotes].note[15]=0;
  nnotes++;
}

static int is_seen(int ibr,int lab,double per)
{
  int i;
  for(i=0;i<nseen;i++)
    if(seen[i].ibr==ibr&&seen[i].lab==lab&&seen[i].per==per)return 1;
  return 0;
}

static void mark_seen(int ibr,int lab,double per)
{
  if(nseen>=capseen){
    int nc=capseen?2*capseen:16;
    BESEEN *ns=(BESEEN *)realloc(seen,sizeof(BESEEN)*(size_t)nc);
    if(!ns)return;
    seen=ns;capseen=nc;
  }
  seen[nseen].ibr=ibr;seen[nseen].lab=lab;seen[nseen].per=per;
  nseen++;
}

/* ---- small numerical helpers (the model's parameters are those in force) ---- */
static void f_of(const double *x,double *f)
{
  double y1[MAXODE],yd[MAXODE];
  int i;
  for(i=0;i<NODE;i++)y1[i]=x[i];
  rhs(0.0,y1,yd,NODE);
  for(i=0;i<NODE;i++)f[i]=yd[i];
}

static void jac_of(const double *x,double *A)
{
  double xs[MAXODE],f1[MAXODE],f2[MAXODE];
  int i,j,n=NODE;
  for(j=0;j<n;j++){
    double d=1.e-6*(1.0+fabs(x[j]));
    for(i=0;i<n;i++)xs[i]=x[i];
    xs[j]=x[j]+d;f_of(xs,f1);
    xs[j]=x[j]-d;f_of(xs,f2);
    for(i=0;i<n;i++)A[i*n+j]=(f1[i]-f2[i])/(2.0*d);
  }
}

/* solve A x = b by Gaussian elimination with partial pivoting; 0 if singular */
static int solve_lin(int n,double *A,double *b)
{
  int i,j,k,p;
  for(i=0;i<n;i++){
    p=i;
    for(k=i+1;k<n;k++)if(fabs(A[k*n+i])>fabs(A[p*n+i]))p=k;
    if(fabs(A[p*n+i])<1.e-300)return 0;
    if(p!=i){
      for(j=0;j<n;j++){double t=A[i*n+j];A[i*n+j]=A[p*n+j];A[p*n+j]=t;}
      {double t=b[i];b[i]=b[p];b[p]=t;}
    }
    for(k=i+1;k<n;k++){
      double m=A[k*n+i]/A[i*n+i];
      for(j=i;j<n;j++)A[k*n+j]-=m*A[i*n+j];
      b[k]-=m*b[i];
    }
  }
  for(i=n-1;i>=0;i--){
    double s=b[i];
    for(j=i+1;j<n;j++)s-=A[i*n+j]*b[j];
    b[i]=s/A[i*n+i];
  }
  return 1;
}

/* Newton's method for an equilibrium from x (changed in place); 1 if it converged */
static int newton_eq(double *x)
{
  int n=NODE,it,i;
  double *A=(double *)malloc(sizeof(double)*(size_t)n*n),*f=(double *)malloc(sizeof(double)*(size_t)n);
  int ok=0;
  if(!A||!f){free(A);free(f);return 0;}
  for(it=0;it<60;it++){
    double nrm=0.0,dn=0.0,xn=0.0;
    f_of(x,f);
    jac_of(x,A);
    for(i=0;i<n;i++){nrm+=fabs(f[i]);f[i]=-f[i];}
    if(!solve_lin(n,A,f))break;
    for(i=0;i<n;i++){x[i]+=f[i];dn+=fabs(f[i]);xn+=fabs(x[i]);}
    if(dn<1.e-11*(1.0+xn)){ok=1;break;}
    if(!(dn<1.e30))break;
  }
  free(A);free(f);
  return ok;
}

/* eigenvalues of the Jacobian at x: ev[2*i], ev[2*i+1] */
static int eigs_at(const double *x,double *ev)
{
  int n=NODE,i,j,ier=0;
  double *A=(double *)malloc(sizeof(double)*(size_t)n*n),*cm=(double *)malloc(sizeof(double)*(size_t)n*n);
  double *work=(double *)malloc(sizeof(double)*(size_t)n);
  if(!A||!cm||!work){free(A);free(cm);free(work);return 0;}
  jac_of(x,A);
  for(i=0;i<n;i++)for(j=0;j<n;j++)cm[i+j*n]=A[i*n+j];
  eigen(n,cm,ev,work,&ier);
  free(A);free(cm);free(work);
  return ier==0;
}

/* the orbit that AUTO saved for this label: nr rows of n states (n=NODE).  The caller frees *U. */
static int read_orbit(int lab,double **U,int *nr)
{
  char fname[260];
  FILE *fp;
  int nrow,ndim,i,j,n=NODE;
  double u[NAUTO],t;
  double *buf;
  sprintf(fname,"%s.s",this_auto_file);
  fp=fopen(fname,"r");
  if(fp==NULL)return 0;
  if(!move_to_label(lab,&nrow,&ndim,fp)||nrow<8||ndim<1||ndim>NAUTO){fclose(fp);return 0;}
  buf=(double *)calloc((size_t)nrow*n,sizeof(double));
  if(!buf){fclose(fp);return 0;}
  for(i=0;i<nrow;i++){
    get_a_row(u,&t,ndim,fp);
    for(j=0;j<n&&j<ndim;j++)buf[(size_t)i*n+j]=u[j];
  }
  fclose(fp);
  *U=buf;*nr=nrow;
  return 1;
}

/* number of eigenvalues with real part > tol, < -tol; and whether the single one on a side is real */
static void count_eigs(const double *ev,int n,int *nplus,int *nminus,int *plusreal,int *minusreal)
{
  int i;
  *nplus=*nminus=0;*plusreal=*minusreal=1;
  for(i=0;i<n;i++){
    double re=ev[2*i],im=ev[2*i+1];
    if(re>1.e-9){(*nplus)++;if(fabs(im)>1.e-9*(1.0+fabs(re)))*plusreal=0;}
    if(re<-1.e-9){(*nminus)++;if(fabs(im)>1.e-9*(1.0+fabs(re)))*minusreal=0;}
  }
}

/* Classify the end of one branch.  pts[0..m-1] are its points in order.  Returns 1 if there is something to report. */
static int classify_branch(DIAGRAM **pts,int m,DIAGRAM **all,int nall)
{
  DIAGRAM *last;
  int n=NODE,k,i,icp1;
  double Tmin=1.e300,*U=NULL;
  int nr=0,best=-1;
  double *sz,*y,*f,*xe,bs=1.e300,smax=0.0,range;
  double saved[8],parrow[8],pbar;
  int result=0;
  /* The last point of a run is stored twice, as an ordinary point and as the labelled end point: keep one (the labelled one),
     so that "the period is rising" is not defeated by two equal values. */
  {
    int w=0;
    for(k=0;k<m;k++){
      if(w>0&&pts[k]->per==pts[w-1]->per&&pts[k]->par[pts[k]->icp1]==pts[w-1]->par[pts[w-1]->icp1]){
        if(pts[k]->lab>0)pts[w-1]=pts[k];
        continue;
      }
      pts[w++]=pts[k];
    }
    m=w;
  }
  if(m<1)return 0;
  last=pts[m-1];
  icp1=last->icp1;
  if(m<6||last->lab<=0||icp1<0||icp1>=NAutoPar)return 0;
  for(k=0;k<m;k++)if(pts[k]->per<Tmin)Tmin=pts[k]->per;
  /* The parameter of the last point is not reliable: a very long orbit is computed with a mesh that cannot resolve it and the
     last few points jitter.  Use the median of the last few. */
  {
    double v[6],t;
    int nv=0,a,b;
    for(k=m-1;k>=0&&nv<6;k--)v[nv++]=pts[k]->par[icp1];
    for(a=0;a<nv;a++)for(b=a+1;b<nv;b++)if(v[b]<v[a]){t=v[a];v[a]=v[b];v[b]=t;}
    pbar=(nv%2)?v[nv/2]:0.5*(v[nv/2-1]+v[nv/2]);
    for(a=0;a<8;a++)parrow[a]=last->par[a];
    parrow[icp1]=pbar;
  }
  for(k=m-4;k<m-1;k++)if(!(pts[k+1]->per>pts[k]->per))return 0;   /* the period is rising at the end */
  if(!(last->per>2.0*Tmin))return 0;                              /* and has grown well beyond its smallest value */
  if(is_seen(last->ibr,last->lab,last->per))return 0;
  if(!read_orbit(last->lab,&U,&nr))return 0;

  sz=(double *)calloc((size_t)(4*n),sizeof(double));
  if(!sz){free(U);return 0;}
  y=sz+n;f=y+n;xe=f+n;

  /* the model with the parameters of the last orbit */
  for(i=0;i<NAutoPar&&i<8;i++){saved[i]=constants[Auto_index_to_array[i]];constants[Auto_index_to_array[i]]=last->par[i];}
  evaluate_derived();
  redo_all_fun_tables();

  for(i=0;i<n;i++){
    double mn=1.e300,mx=-1.e300;
    for(k=0;k<nr;k++){double v=U[(size_t)k*n+i];if(v<mn)mn=v;if(v>mx)mx=v;}
    sz[i]=mx-mn;if(sz[i]<1.e-9)sz[i]=1.e-9;
  }
  /* where the orbit moves most slowly: |F| with each component scaled by the range of its variable */
  for(k=0;k<nr;k++){
    double sp=0.0;
    f_of(U+(size_t)k*n,f);
    for(i=0;i<n;i++)sp+=(f[i]/sz[i])*(f[i]/sz[i]);
    if(sp>smax)smax=sp;
    if(sp<bs){bs=sp;best=k;}
  }
  if(best>=0&&smax>0.0){
    int snic=0,hom=0;
    char note[120]="";
    int kind=0;
    DIAGRAM *lp=NULL;
    for(i=0;i<n;i++)y[i]=U[(size_t)best*n+i];
    range=fabs(Auto.rl1-Auto.rl0);if(!(range>0.0))range=fabs(Auto.xmax-Auto.xmin);if(!(range>0.0))range=1.0;

    /* 1. a fold of equilibria on the same parameter, close in parameter and in state */
    for(k=0;k<nall;k++){
      DIAGRAM *d=all[k];
      int ii=d->itp%10,j;
      double dd=0.0;
      if(d->ibr<=0||d->flag2!=0||d->icp1!=icp1)continue;
      if(!(ii==2||ii==5)||d->lab<=0)continue;
      if(fabs(d->par[icp1]-last->par[icp1])>=0.02*range)continue;
      for(j=0;j<n;j++){double q=fabs(d->ubar[j]-y[j])/sz[j];if(q>dd)dd=q;}
      if(dd<0.15){lp=d;break;}
    }
    if(lp!=NULL){
      snic=1;kind=BE_SNIC_LP;
      sprintf(note,"fold LP%d nearby",lp->lab);
    }
    else {
      for(i=0;i<n;i++)xe[i]=y[i];
      if(!newton_eq(xe)){
        /* 2. no equilibrium where the orbit is slowest: just past a fold if it nearly stops there */
        if(sqrt(bs)<1.e-3*sqrt(smax)){snic=1;kind=BE_SNIC_GHOST;sprintf(note,"ghost of a saddle-node");}
      }
      else {
        double *ev=(double *)calloc((size_t)(2*n),sizeof(double));
        double lo=1.e300,hi=0.0;
        double dd=0.0;
        if(ev&&eigs_at(xe,ev)){
          for(i=0;i<n;i++){double a=hypot(ev[2*i],ev[2*i+1]);if(a<lo)lo=a;if(a>hi)hi=a;}
          for(i=0;i<n;i++){double q=fabs(xe[i]-y[i])/sz[i];if(q>dd)dd=q;}
          /* 3. an equilibrium there with an eigenvalue close to zero */
          if(dd<0.1&&lo<0.02*hi){snic=1;kind=BE_SNIC_EIG;sprintf(note,"eigenvalue near zero");}
          else {
            /* 4. the orbit comes close to it, and it is a saddle with one real unstable (or stable) direction */
            double dmin=1.e300;
            int np,nm,pr,mr;
            for(k=0;k<nr;k++){
              double q=0.0;
              for(i=0;i<n;i++){double a=fabs(U[(size_t)k*n+i]-xe[i])/sz[i];if(a>q)q=a;}
              if(q<dmin)dmin=q;
            }
            count_eigs(ev,n,&np,&nm,&pr,&mr);
            if(dmin<0.05&&np>=1&&nm>=1){
              if(np==1&&pr){hom=1;kind=BE_HOM;}
              else if(nm==1&&mr){hom=1;kind=BE_HOM;}
              if(hom){
                /* the dimensions of the unstable and stable manifolds of the saddle */
                {
                  int nu=np,ns=nm;
                  char nn[32];
                  sprintf(nn,"HOM?");
                  add_note(last->ibr,last->lab,nn);
                  auto_prefill_homoclinic(xe,nu,ns);
                  codim2_record_end(C2_HOM,icp1,parrow,xe,n,last->per,last->ibr,last->lab,nu,ns,(np==1&&pr)?0:1,"");
                  plintf("Branch %d ends with its period (%g) still growing: the orbits pass close to a saddle with %d unstable and %d stable directions, so a homoclinic orbit is probably near %s = %g.  The saddle is loaded for Run, Homoclinic; click its HOM? row in the table of special points to import the last orbit.\n",
                         -last->ibr,last->per,nu,ns,upar_names[AutoPar[icp1]],pbar);
                  result=1;
                }
              }
            }
          }
        }
        free(ev);
      }
    }
    if(snic){
      /* the point the SNIC is about: the fold itself if there is one on the diagram, else the end of the branch */
      int lab=lp?lp->lab:last->lab,ibr=lp?lp->ibr:last->ibr;
      const double *par=lp?lp->par:parrow;
      const double *u=lp?lp->ubar:y;
      add_note(ibr,lab,lp?"SNIC":"SNIC?");
      codim2_record_end(C2_SNIC,icp1,par,u,n,last->per,ibr,lab,0,0,0,note);
      plintf("Branch %d ends with its period (%g) growing without bound as the orbits %s: probably a SNIC (saddle-node on an invariant circle) near %s = %g.\n",
             -last->ibr,last->per,
             kind==BE_SNIC_LP?"approach the fold of the equilibria":(kind==BE_SNIC_GHOST?"almost stop with no equilibrium there (the ghost of a saddle-node just past a fold)":"pass an equilibrium with an eigenvalue near zero"),
             upar_names[AutoPar[icp1]],par[icp1]);
      result=1;
    }
  }
  for(i=0;i<NAutoPar&&i<8;i++)constants[Auto_index_to_array[i]]=saved[i];
  evaluate_derived();
  redo_all_fun_tables();
  mark_seen(last->ibr,last->lab,last->per);
  free(sz);free(U);
  return result;
}

int classify_cycle_ends(void)
{
  DIAGRAM *d,**all,**pts;
  int nall=0,i,j,found=0,*ibrs,nibr=0;
  if(DelayFlag||NODE<2||bifd==NULL)return 0;
  for(d=bifd;d!=NULL;d=d->next)nall++;
  all=(DIAGRAM **)malloc(sizeof(DIAGRAM *)*(size_t)(nall+1));
  pts=(DIAGRAM **)malloc(sizeof(DIAGRAM *)*(size_t)(nall+1));
  ibrs=(int *)malloc(sizeof(int)*(size_t)(nall+1));
  if(!all||!pts||!ibrs){free(all);free(pts);free(ibrs);return 0;}
  i=0;
  for(d=bifd;d!=NULL;d=d->next)all[i++]=d;
  for(i=0;i<nall;i++){
    d=all[i];
    if(d->ibr<0&&d->flag2==0){
      for(j=0;j<nibr;j++)if(ibrs[j]==d->ibr)break;
      if(j==nibr)ibrs[nibr++]=d->ibr;
    }
  }
  for(j=0;j<nibr;j++){
    int m=0;
    for(i=0;i<nall;i++)if(all[i]->ibr==ibrs[j]&&all[i]->flag2==0&&all[i]->per>0.0)pts[m++]=all[i];
    if(m>0)found+=classify_branch(pts,m,all,nall);
  }
  free(all);free(pts);free(ibrs);
  return found;
}
