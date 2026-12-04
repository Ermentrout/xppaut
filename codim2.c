/*
  codim2.c -- the table of codimension-two points found on two-parameter curves, and its window.

  The points come from codim2_stream() (hopf_l1.c) as the diagram is drawn; add_point() in auto_nox.c records each
  new one here.  Because the diagram is redrawn from its stored points, the table needs no other bookkeeping: a
  loaded diagram refills it, resetting the diagram empties it.

  Clicking a row
     * puts a horizontal and a vertical line through the point in the two-parameter diagram,
     * sets the two parameters of the curve to their values there, and the initial conditions to the
       equilibrium, so it can be looked at in the phase plane (the plot is redrawn, with the equilibrium marked).
*/
#include "codim2ui.h"
#include "ggets.h"
#include "graphics.h"
#include "init_conds.h"
#include "many_pops.h"
#include "menudrive.h"
#include "nullcline.h"
#include "pop_list.h"
#include "derived.h"
#include "tabular.h"
#include "diagram.h"
#include "stdfix.h"
#include <math.h>
#include "struct.h"
#include "xpplim.h"
#include "parserslow.h"
#include <X11/Xlib.h>
#include <X11/Xutil.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern Display *display;
extern int screen;
extern GC gc,small_gc;
extern int DCURXs,DCURYs,CURY_OFFs,DCURX,DCURY,CURY_OFF;
extern unsigned int MyBackColor,MyForeColor;
extern int NODE,NAutoPar,AutoPar[8];
extern char upar_names[MAXPAR][11];
extern char uvar_names[MAXODE][12];
extern double last_ic[MAXODE];
extern GRAPH *MyGraph;
extern Window draw_win;
extern int SCALEX;
extern int XPPBatch;
void wm_register_close(Window top,Window btn);
void auto_prefill_homoclinic(const double *x,int nu,int ns);
void load_auto_orbitx(int ibr,int flag,int lab,double per);
void branch_end_clear(void);
void auto_clear_grab(void);

typedef struct {
  int type,kind,curve,icp1,icp2,nu;
  int oneparam,ibr,lab,nunst,nstab,rev;   /* the end of a branch of periodic orbits: its parameter and period */
  double per;
  char name1[12],name2[12],eig[72];
  double p1,p2,par[8];
  double *u;
} C2ROW;

static C2ROW *rows=NULL;
static int nrows=0,caprows=0,sel=-1,istart=0,autoopened=0;

#define NVIS 14

static struct {
  int flag;
  Window base,list,close,expo,up,down;
  int rowh,wid,hdr;
} cw;

static void draw_list(void);

/* interpolation leaves noise like 3e-15 where the value is really 0 */
static double c2_clean(double v){ return (fabs(v)<1.e-11)?0.0:v; }

int codim2_nrows(void){ return nrows; }

void codim2_clear(void)
{
  int i;
  for(i=0;i<nrows;i++)free(rows[i].u);
  free(rows);
  rows=NULL;
  nrows=caprows=0;
  sel=-1;
  istart=0;
  autoopened=0;
  branch_end_clear();
  codim2_cross_off();
  if(cw.flag)draw_list();
}

static void draw_toggle_label(Window w,char *s)
{
  XDrawString(display,w,small_gc,5,CURY_OFFs,s,strlen(s));
}

static void draw_list(void)
{
  int i,y,vis;
  char buf[200],a[60],b[60];
  if(!cw.flag)return;
  XClearWindow(display,cw.list);
  XSetForeground(display,small_gc,MyForeColor);
  sprintf(buf,"Type  %-24s%-24s%s","first parameter","second parameter","eigenvalues (smallest)");
  XDrawString(display,cw.list,small_gc,4,CURY_OFFs,buf,strlen(buf));
  XDrawLine(display,cw.list,small_gc,0,cw.rowh-1,cw.wid,cw.rowh-1);
  vis=nrows-istart;
  if(vis>NVIS)vis=NVIS;
  if(nrows==0){
    sprintf(buf,"(none found yet: run two-parameter fold or Hopf curves)");
    XDrawString(display,cw.list,small_gc,4,cw.rowh+CURY_OFFs,buf,strlen(buf));
    return;
  }
  for(i=0;i<vis;i++){
    C2ROW *r=&rows[istart+i];
    y=cw.rowh*(i+1);
    sprintf(a,"%s=%.7g",r->name1,c2_clean(r->p1));
    if(r->oneparam)sprintf(b,"T=%.6g",r->per);
    else sprintf(b,"%s=%.7g",r->name2,c2_clean(r->p2));
    sprintf(buf,"%-4s  %-24s%-24s%s",c2_names[r->type],a,b,r->eig);
    if(istart+i==sel){
      XSetForeground(display,small_gc,MyForeColor);
      XFillRectangle(display,cw.list,small_gc,0,y,cw.wid,cw.rowh);
      XSetForeground(display,small_gc,MyBackColor);
      XDrawString(display,cw.list,small_gc,4,y+CURY_OFFs,buf,strlen(buf));
      XSetForeground(display,small_gc,MyForeColor);
    }
    else
      XDrawString(display,cw.list,small_gc,4,y+CURY_OFFs,buf,strlen(buf));
  }
}

void codim2_open(void)
{
  int hgt,x=40,y=80,bh;
  XTextProperty winname,iconame;
  XSizeHints size_hints;
  char *name[]={"Codim-2 points"},*iname[]={"Codim2"};
  if(cw.flag){
    XRaiseWindow(display,cw.base);
    return;
  }
  hgt=DCURYs+4;
  cw.rowh=hgt;
  cw.wid=84*DCURXs;
  bh=hgt+8;
  cw.hdr=bh;
  /* to the right of the main window, where it does not cover AUTO's menu; pulled back if that is off the screen */
  x=SCALEX+30;
  if(x+cw.wid+2*DCURXs+20>DisplayWidth(display,screen))x=DisplayWidth(display,screen)-cw.wid-2*DCURXs-20;
  if(x<0)x=0;
  y=40;
  {
    int height=bh+(NVIS+1)*cw.rowh+4;
    cw.base=make_plain_window(RootWindow(display,screen),x,y,cw.wid+2*DCURXs+10,height,4);
    XStringListToTextProperty(name,1,&winname);
    XStringListToTextProperty(iname,1,&iconame);
    size_hints.flags=PPosition|PSize|PMinSize|PMaxSize;
    size_hints.x=x;
    size_hints.y=y;
    size_hints.width=cw.wid+2*DCURXs+10;
    size_hints.height=height;
    size_hints.min_width=size_hints.max_width=size_hints.width;
    size_hints.min_height=size_hints.max_height=height;
    XSetWMProperties(display,cw.base,&winname,&iconame,NULL,0,&size_hints,NULL,NULL);
    cw.close=make_button(cw.base,2,2,7*DCURXs,hgt,1);
    cw.expo=make_button(cw.base,2+8*DCURXs,2,8*DCURXs,hgt,1);
    cw.up=make_window(cw.base,cw.wid+4,bh,2*DCURXs+4,hgt,1);
    cw.down=make_window(cw.base,cw.wid+4,bh+2*hgt,2*DCURXs+4,hgt,1);
    cw.list=make_plain_window(cw.base,0,bh,cw.wid,(NVIS+1)*cw.rowh,0);
    XSelectInput(display,cw.list,ExposureMask|ButtonPressMask);
    XSelectInput(display,cw.up,ExposureMask|ButtonPressMask|EnterWindowMask|LeaveWindowMask);
    XSelectInput(display,cw.down,ExposureMask|ButtonPressMask|EnterWindowMask|LeaveWindowMask);
    wm_register_close(cw.base,cw.close);
    cw.flag=1;
  }
}

void codim2_close(void)
{
  if(!cw.flag)return;
  cw.flag=0;
  XDestroySubwindows(display,cw.base);
  XDestroyWindow(display,cw.base);
}

void codim2_expose(Window w)
{
  if(!cw.flag)return;
  if(w==cw.list){draw_list();return;}
  if(w==cw.close){draw_toggle_label(w,"Close");return;}
  if(w==cw.expo){draw_toggle_label(w,"Export");return;}
  if(w==cw.up){
    XDrawString(display,w,small_gc,5,CURY_OFFs,"^",1);
    return;
  }
  if(w==cw.down){
    XDrawString(display,w,small_gc,5,CURY_OFFs,"v",1);
    return;
  }
}

void codim2_enter(Window w,int b)
{
  if(!cw.flag)return;
  if(w==cw.close||w==cw.expo||w==cw.up||w==cw.down)
    XSetWindowBorderWidth(display,w,b);
}

/* ---- the table ---- */

int codim2_record(C2EVENT *ev,int icp1,int icp2,double tol1,double tol2)
{
  int i,n=NODE;
  double p1=ev->par[icp1],p2=(icp2<NAutoPar)?ev->par[icp2]:ev->par[icp1];
  C2ROW *r;
  for(i=0;i<nrows;i++){
    double d1,d2;
    if(rows[i].type!=ev->type||rows[i].icp1!=icp1||rows[i].icp2!=icp2)continue;
    d1=fabs(rows[i].p1-p1);
    d2=fabs(rows[i].p2-p2);
    /* the same point met again, because the diagram is redrawn: identical values */
    if(d1<=1.e-9*(1.0+fabs(p1))&&d2<=1.e-9*(1.0+fabs(p2)))return 0;
    /* The same codim-2 point is found again when two runs of the continuation cover the same stretch of curve
       (e.g. both ways from a fold, or a BT or zero-Hopf point that is on a fold curve and a Hopf curve): the
       positions then differ a little, by the interpolation error.  Points found on the SAME run are always
       different points, however close (generalized Hopf points can come in pairs near a BT). */
    if(rows[i].curve!=ev->curve&&d1<tol1&&d2<tol2)return 0;
  }
  if(nrows>=caprows){
    int nc=caprows?2*caprows:32;
    C2ROW *nr=(C2ROW *)realloc(rows,sizeof(C2ROW)*(size_t)nc);
    if(!nr)return 0;
    rows=nr;
    caprows=nc;
  }
  r=&rows[nrows];
  memset(r,0,sizeof(C2ROW));
  r->type=ev->type;
  r->kind=ev->kind;
  r->curve=ev->curve;
  r->icp1=icp1;
  r->icp2=icp2;
  r->p1=p1;
  r->p2=p2;
  for(i=0;i<8;i++)r->par[i]=ev->par[i];
  strncpy(r->name1,upar_names[AutoPar[icp1]],11);
  r->name1[11]=0;
  strncpy(r->name2,upar_names[AutoPar[(icp2<NAutoPar)?icp2:icp1]],11);
  r->name2[11]=0;
  r->nu=n;
  r->u=(double *)malloc(sizeof(double)*(size_t)(n>0?n:1));
  if(r->u)for(i=0;i<n;i++)r->u[i]=ev->u[i];
  codim2_eigs(ev->par,r->u?r->u:ev->u,r->eig,(int)sizeof(r->eig));
  nrows++;
  plintf("%s: %s = %.8g, %s = %.8g\n",c2_names[r->type],r->name1,c2_clean(r->p1),r->name2,c2_clean(r->p2));
  if(!autoopened&&!XPPBatch){
    autoopened=1;
    codim2_open();
  }
  if(cw.flag)draw_list();
  return 1;
}

/* a row was clicked */
static void codim2_goto(int k)
{
  C2ROW *r;
  int i;
  char msg[160];
  if(k<0||k>=nrows)return;
  sel=k;
  r=&rows[k];
  draw_list();

  /* the lines in the two-parameter diagram (not for the end of a branch of periodic orbits, which is a one-parameter notion) */
  if(!r->oneparam)codim2_set_cross(r->p1,r->p2,r->icp1,r->icp2);

  /* the parameters of the curve and the equilibrium, so that they can be looked at in the ODE/phase plane */
  /* every parameter AUTO was using, not only the two of the curve, so that the model is the one the curve was
     computed for (a slot that repeats an earlier parameter is skipped; the two of the curve are set last) */
  for(i=0;i<NAutoPar&&i<8;i++){
    int j,dup=0;
    for(j=0;j<i;j++)if(AutoPar[j]==AutoPar[i])dup=1;
    if(!dup)set_val(upar_names[AutoPar[i]],r->par[i]);
  }
  set_val(r->name1,r->p1);
  if(r->icp2!=r->icp1)set_val(r->name2,r->p2);
  if(r->u)for(i=0;i<r->nu&&i<NODE;i++)last_ic[i]=r->u[i];
  evaluate_derived();
  redo_all_fun_tables();
  redraw_params();
  redraw_ics();
  if(!XPPBatch){
    clr_all_scrns();
    redraw_dfield();
    create_new_cline();
    draw_label(draw_win);
    /* mark the equilibrium (only if the plot is a phase plane of two of the variables) */
    if(r->u&&!MyGraph->ThreeDFlag&&!MyGraph->TimeFlag&&
       MyGraph->xv[0]>=1&&MyGraph->xv[0]<=NODE&&MyGraph->yv[0]>=1&&MyGraph->yv[0]<=NODE)
      eq_symb(r->u,1);
  }
  if(r->oneparam&&r->type==C2_HOM){
    /* Set up for Run, Homoclinic in AUTO: the last orbit of the branch goes into the data browser (as Import orbit does), and the
       saddle and the dimensions of its manifolds are what the Homoclinic info dialog will show. */
    auto_prefill_homoclinic(r->u,r->nunst,r->nstab);
    auto_clear_grab();   /* a point that is still grabbed would make Run offer its own menu, not the Start menu */
    if(r->lab>0)load_auto_orbitx(r->ibr,1,r->lab,r->per);
    if(!XPPBatch&&r->u&&!MyGraph->ThreeDFlag&&!MyGraph->TimeFlag&&
       MyGraph->xv[0]>=1&&MyGraph->xv[0]<=NODE&&MyGraph->yv[0]>=1&&MyGraph->yv[0]<=NODE)
      eq_symb(r->u,1);
    sprintf(msg,"HOM? at %s=%.6g (T=%.6g): orbit and saddle loaded, grab cleared; now Run, Homoclinic in AUTO   saddle eigenvalues: %s",r->name1,r->p1,r->per,r->eig);
  }
  else if(r->oneparam)
    sprintf(msg,"%s at %s=%.6g (T=%.6g): %s",c2_names[r->type],r->name1,r->p1,r->per,r->eig);
  else
    sprintf(msg,"%s at %s=%.6g, %s=%.6g   eigenvalues: %s",c2_names[r->type],r->name1,r->p1,r->name2,r->p2,r->eig);
  bottom_msg(2,msg);
}

static void export_table(void)
{
  char filename[256];
  FILE *fp;
  int i,j;
  if(nrows==0){err_msg("There are no codim-2 points to write");return;}
  strcpy(filename,"codim2.dat");
  if(file_selector("Write codim-2 points",filename,"*.dat")==0)return;
  fp=fopen(filename,"w");
  if(fp==NULL){err_msg("Can't open file");return;}
  fprintf(fp,"# type  param1  value1  param2  value2  equilibrium (%d values)\n",NODE);
  for(i=0;i<nrows;i++){
    fprintf(fp,"%s %s %.12g %s %.12g",c2_names[rows[i].type],rows[i].name1,c2_clean(rows[i].p1),rows[i].name2,c2_clean(rows[i].p2));
    for(j=0;j<rows[i].nu;j++)fprintf(fp," %.12g",rows[i].u?rows[i].u[j]:0.0);
    fprintf(fp,"\n");
  }
  fclose(fp);
}

static void scroll(int d)
{
  int ni=istart+d;
  if(ni>nrows-NVIS)ni=nrows-NVIS;
  if(ni<0)ni=0;
  if(ni!=istart){istart=ni;draw_list();}
}

void codim2_button(XEvent ev)
{
  Window w=ev.xbutton.window;
  if(!cw.flag)return;
  if(w==cw.close){codim2_close();return;}
  if(w==cw.expo){export_table();return;}
  if(w==cw.up){scroll(-NVIS+1);return;}
  if(w==cw.down){scroll(NVIS-1);return;}
  if(w==cw.list){
    if(ev.xbutton.button==4){scroll(-3);return;}
    if(ev.xbutton.button==5){scroll(3);return;}
    {
      int r=ev.xbutton.y/cw.rowh-1;
      if(r>=0&&r<NVIS&&istart+r<nrows)codim2_goto(istart+r);
    }
  }
}


/* The end of a branch of periodic orbits whose period is growing (see branchend.c): a SNIC, or a homoclinic orbit
   to a saddle.  The row has the parameter and the period, and in the last column what it is (or the saddle's
   eigenvalues). */
int codim2_record_end(int type,int icp1,const double *par,const double *u,int n,double per,
		      int ibr,int lab,int nu,int ns,int rev,const char *note)
{
  int i;
  C2ROW *r;
  for(i=0;i<nrows;i++)
    if(rows[i].oneparam&&rows[i].type==type&&rows[i].ibr==ibr&&rows[i].lab==lab)return 0;
  if(nrows>=caprows){
    int nc=caprows?2*caprows:32;
    C2ROW *nr=(C2ROW *)realloc(rows,sizeof(C2ROW)*(size_t)nc);
    if(!nr)return 0;
    rows=nr;
    caprows=nc;
  }
  r=&rows[nrows];
  memset(r,0,sizeof(C2ROW));
  r->type=type;
  r->oneparam=1;
  r->icp1=r->icp2=icp1;
  r->p1=par[icp1];
  r->p2=per;
  r->per=per;
  r->ibr=ibr;
  r->lab=lab;
  r->nunst=nu;
  r->nstab=ns;
  r->rev=rev;
  for(i=0;i<8;i++)r->par[i]=par[i];
  strncpy(r->name1,upar_names[AutoPar[icp1]],11);r->name1[11]=0;
  strcpy(r->name2,"T");
  r->nu=n;
  r->u=(double *)malloc(sizeof(double)*(size_t)(n>0?n:1));
  if(r->u)for(i=0;i<n;i++)r->u[i]=u[i];
  if(type==C2_HOM){
    double ev[1]={0};(void)ev;
    codim2_eigs(par,u,r->eig,(int)sizeof(r->eig));   /* the saddle's eigenvalues */
  }
  else {
    strncpy(r->eig,note,sizeof(r->eig)-1);r->eig[sizeof(r->eig)-1]=0;
  }
  nrows++;
  if(!autoopened&&!XPPBatch){
    autoopened=1;
    codim2_open();
  }
  if(cw.flag)draw_list();
  return 1;
}
