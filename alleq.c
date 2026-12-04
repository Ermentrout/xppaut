#include "alleq.h"
#include "gear.h"
#include "ggets.h"
#include "integrate.h"
#include "stdfix.h"
#include "struct.h"
#include "xpplim.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
  All equilibria of a planar flow
  -------------------------------
  The right hand sides f and g are tabulated on a grid covering the plot
  window.  An equilibrium can only sit in a cell where BOTH f and g change
  sign (both nullclines pass through it), so only those cells are searched:
  Newton's method is started from a few points in the cell.  Roots are
  collected without duplicates and then handed one by one to do_sing(), which
  classifies them, draws the marker and (as requested) the manifolds.
*/

extern GRAPH *MyGraph;
extern int NODE,NMarkov,METHOD,DelayFlag;
extern int PAR_FOL,SHOOT,STORFLAG,POIMAP,EVEC_ITER;
extern double NEWT_ERR,EVEC_ERR,BOUND,TRANS;
extern double last_ic[MAXODE];
extern int (*rhs)();
extern int SingDrawStable,SingDrawUnstable,SingDrawStrongStable,SingDrawStrongUnstable,SlideEqQuiet;

int AllEqUnstable=1,AllEqStable=0,AllEqStrong=0,AllEqStrongU=0;

#define ALLEQ_GRID 120
#define ALLEQ_MAX 200
#define ALLEQ_TRIES 6000   /* give up on pathological (e.g. f==0) problems */

static int ax,ay;   /* 0-based indices of the variables on the x and y axes */

static void fg(double x,double y,double *f,double *g)
{
  double y1[MAXODE],yd[MAXODE];
  int i;
  for(i=0;i<NODE;i++)y1[i]=last_ic[i];
  y1[ax]=x;
  y1[ay]=y;
  rhs(0.0,y1,yd,NODE);
  *f=yd[ax];
  *g=yd[ay];
}

/* Newton's method from (*px,*py); 1 if it converged */
static int newton2(double *px,double *py,double maxstep)
{
  double x=*px,y=*py,f,g,fx,fy,gx,gy,f2,g2,hx,hy,det,dx,dy,s;
  int it;
  for(it=0;it<60;it++){
    fg(x,y,&f,&g);
    hx=1e-7*(1.0+fabs(x));
    hy=1e-7*(1.0+fabs(y));
    fg(x+hx,y,&f2,&g2);
    fx=(f2-f)/hx;
    gx=(g2-g)/hx;
    fg(x,y+hy,&f2,&g2);
    fy=(f2-f)/hy;
    gy=(g2-g)/hy;
    det=fx*gy-fy*gx;
    if(!(fabs(det)>1e-300))return 0;
    dx=(-f*gy+fy*g)/det;
    dy=(-fx*g+gx*f)/det;
    if(!(fabs(dx)<1e300&&fabs(dy)<1e300))return 0;
    s=fabs(dx)>fabs(dy)?fabs(dx):fabs(dy);
    if(s>maxstep){dx*=maxstep/s;dy*=maxstep/s;}   /* keep it local */
    x+=dx;
    y+=dy;
    if(fabs(dx)<1e-11*(1.0+fabs(x))&&fabs(dy)<1e-11*(1.0+fabs(y))){
      *px=x;
      *py=y;
      return 1;
    }
  }
  return 0;
}

static int cmp_x(const void *a,const void *b)
{
  const double *p=(const double *)a,*q=(const double *)b;
  if(p[0]<q[0])return -1;
  if(p[0]>q[0])return 1;
  return 0;
}

int all_equilibria_2d(draw_unstable,draw_stable,draw_strong,draw_strongu,nstable,nsaddle,nunstable,why)
     int draw_unstable,draw_stable,draw_strong,draw_strongu,*nstable,*nsaddle,*nunstable;
     char **why;
{
  static double F[ALLEQ_GRID+1][ALLEQ_GRID+1],G[ALLEQ_GRID+1][ALLEQ_GRID+1];
  double root[ALLEQ_MAX][2];
  int nroot=0,i,j,k,m,ierr,tries=0,dup;
  double xlo,xhi,ylo,yhi,dx,dy,x,y,x0,y0,fmin,fmax,gmin,gmax;
  double xg[MAXODE+1];
  float stab;
  int oldfol=PAR_FOL,oldshoot=SHOOT,oldstor=STORFLAG,oldpoi=POIMAP;
  int oldq=SlideEqQuiet,olds=SingDrawStable,oldu=SingDrawUnstable,oldst=SingDrawStrongStable,oldsu=SingDrawStrongUnstable;
  double oldtrans=TRANS;
  static double seed[5][2]={{.5,.5},{.25,.25},{.75,.25},{.25,.75},{.75,.75}};

  *nstable=*nsaddle=*nunstable=0;
  if(DelayFlag){*why="Not available for delay equations";return -1;}
  if(METHOD==0){*why="Not available for maps";return -1;}
  if(NODE!=2||NMarkov>0){
    *why="All equilibria needs a system with exactly two variables";
    return -1;
  }
  if(MyGraph->ThreeDFlag||MyGraph->TimeFlag||
     MyGraph->xv[0]==MyGraph->yv[0]||
     MyGraph->xv[0]<1||MyGraph->xv[0]>2||MyGraph->yv[0]<1||MyGraph->yv[0]>2){
    *why="Set the plot axes to the two variables first";
    return -1;
  }
  ax=MyGraph->xv[0]-1;
  ay=MyGraph->yv[0]-1;
  xlo=MyGraph->xmin;
  xhi=MyGraph->xmax;
  ylo=MyGraph->ymin;
  yhi=MyGraph->ymax;
  if(!(xhi>xlo)||!(yhi>ylo)){*why="The plot window is empty";return -1;}
  dx=(xhi-xlo)/ALLEQ_GRID;
  dy=(yhi-ylo)/ALLEQ_GRID;

  for(i=0;i<=ALLEQ_GRID;i++)
    for(j=0;j<=ALLEQ_GRID;j++)
      fg(xlo+i*dx,ylo+j*dy,&F[i][j],&G[i][j]);

  for(i=0;i<ALLEQ_GRID&&tries<ALLEQ_TRIES;i++){
    for(j=0;j<ALLEQ_GRID&&tries<ALLEQ_TRIES;j++){
      fmin=fmax=F[i][j];
      gmin=gmax=G[i][j];
      for(k=0;k<4;k++){
        double fv=F[i+(k&1)][j+(k>>1)],gv=G[i+(k&1)][j+(k>>1)];
        if(fv<fmin)fmin=fv;
        if(fv>fmax)fmax=fv;
        if(gv<gmin)gmin=gv;
        if(gv>gmax)gmax=gv;
      }
      if(fmin>0||fmax<0||gmin>0||gmax<0)continue;  /* not both nullclines */
      x0=xlo+i*dx;
      y0=ylo+j*dy;
      for(m=0;m<5;m++){
        x=x0+seed[m][0]*dx;
        y=y0+seed[m][1]*dy;
        tries++;
        if(!newton2(&x,&y,2.0*(dx>dy?dx:dy)))continue;
        if(x<xlo||x>xhi||y<ylo||y>yhi)continue;       /* outside the window */
        dup=0;
        for(k=0;k<nroot;k++)
          if(fabs(root[k][0]-x)<1e-6*(xhi-xlo)&&fabs(root[k][1]-y)<1e-6*(yhi-ylo)){
            dup=1;
            break;
          }
        if(!dup&&nroot<ALLEQ_MAX){
          root[nroot][0]=x;
          root[nroot][1]=y;
          nroot++;
        }
        break;
      }
    }
  }
  qsort(root,nroot,2*sizeof(double),cmp_x);

  /* classify and draw each one with the usual machinery, quietly */
  SlideEqQuiet=1;
  PAR_FOL=1;
  SHOOT=(draw_unstable||draw_stable||draw_strong||draw_strongu);
  STORFLAG=0;
  POIMAP=0;
  TRANS=0.0;
  SingDrawUnstable=draw_unstable;
  SingDrawStable=draw_stable;
  SingDrawStrongStable=draw_strong;
  SingDrawStrongUnstable=draw_strongu;
  for(k=0;k<nroot;k++){
    xg[ax]=root[k][0];
    xg[ay]=root[k][1];
    stab=0.0;
    ierr=1;
    do_sing(xg,NEWT_ERR,EVEC_ERR,BOUND,EVEC_ITER,NODE,&ierr,&stab);
    if(ierr!=0)continue;
    switch((int)stab){
    case 0: (*nstable)++; break;
    case 1: (*nsaddle)++; break;
    default: (*nunstable)++; break;
    }
  }
  SlideEqQuiet=oldq;
  PAR_FOL=oldfol;
  SHOOT=oldshoot;
  STORFLAG=oldstor;
  POIMAP=oldpoi;
  TRANS=oldtrans;
  SingDrawStable=olds;
  SingDrawUnstable=oldu;
  SingDrawStrongStable=oldst;
  SingDrawStrongUnstable=oldsu;
  return nroot;
}
