#include "mapview.h"
#include "xpp_script.h"
#include "init_conds.h"
#include "parserslow.h"
#include "tabular.h"
#include "nullcline.h"
#include "menudrive.h"

#include "arrayplot.h"
#include "lunch-new.h"
#include "volterra2.h"
#include "calc.h"
#include "delay_handle.h"
#include "integrate.h"
#include "eig_list.h"
#include "graf_par.h"

#include "stdfix.h" 
#include <string.h>
#include <strings.h>
#include "browse.h"
#include "load_eqn.h"

/*    This makes a big box with windows that have the names of the
       variables and their current initial data, parameters, BCs
       etc

         This also has the slider boxes

        This also has the file selector gadget
This also has the clone gadget
*/

#include <dirent.h>
#include <X11/Xlib.h>
#include <X11/Xutil.h>
#include <stdio.h>
#include <math.h>
#ifndef WCTYPE
#include <ctype.h>
#else
#include <wctype.h>
#endif

#include <time.h>
#include "xpplim.h"
#include "ic.bitmap"
#include "param.bitmap"
#include "delay.bitmap"

#include "filebrowse.bitmap"
#include "pageup.bitmap"
#include "pagedn.bitmap"
#include "lineup.bitmap"
#include "linedn.bitmap"
#include "home.bitmap"
#include "start.bitmap"


#include "bc.bitmap"
#include "shoot.h"
#include "ggets.h"

#include "pop_list.h"
#include "read_dir.h"
#include "derived.h"
#include "gear.h"
#include "alleq.h"
#include "form_ode.h"
#include "many_pops.h"

#include "mykeydef.h"
#define HOTWILD 2
#define HOTFILE 1

#define READEM 1
#define WRITEM 0
#define MAX_LEN_SBOX 25

#define MAXLINES 5000
extern char *save_eqn[MAXLINES];
extern int NLINES;
extern Display *display;
extern int screen,Xup;
extern GC gc, small_gc;
extern Window main_win,draw_win;
extern int DCURX,DCURXs,DCURY,DCURYs,CURY_OFFs,CURY_OFF;
extern int NDELAYS;
/*extern char UserBGBitmap[100];*/
extern char UserBGBitmap[XPP_MAX_NAME];
extern int SuppressBounds;
extern double DELAY;
extern unsigned int MyBackColor,MyForeColor,MyMainWinColor,MyDrawWinColor;
extern int noicon;
#define PARAMBOX 1
#define ICBOX 2
#define DELAYBOX 3
#define BCBOX 4
#define BOXEVENT  (ButtonPressMask 	|\
		KeyPressMask		|\
		ExposureMask		|\
		StructureNotifyMask	|\
		LeaveWindowMask		|\
		EnterWindowMask)

#define BOXDONE -2

#define EDIT_WAIT 0
#define EDIT_NEXT 1
#define EDIT_ESC 2
#define EDIT_DONE 3


extern char cur_dir[];


FILESEL filesel;

extern FILEINFO my_ff;

extern int NUPAR,NODE,NEQ,NMarkov;
extern char upar_names[MAXPAR][11],uvar_names[MAXODE][12];
extern char delay_string[MAXODE][80];
extern double default_val[MAXPAR];
extern double last_ic[MAXODE];
extern double default_ic[MAXODE];



PAR_SLIDER my_par_slide[MAX_PAR_SLIDERS];
extern OptionsSet notAlreadySet;

extern char SLIDERVAR[MAX_PAR_SLIDERS][20];
extern double SLIDERLO[MAX_PAR_SLIDERS];
extern double SLIDERHI[MAX_PAR_SLIDERS];
extern int SCALEX,SCALEY;
extern Window main_win;
void slider_relayout(void);

/* number of slider rows showing (3 sliders each) and the +/- buttons that
   add or remove a row; they live at the right end of the bottom row */
static int n_slide_rows=1;
static Window slide_plus=0,slide_minus=0;
/* the global "eq" and "tr" switches next to the +/- */
static Window slide_eqw=0,slide_trw=0,slide_allw=0,slide_sepw=0,slide_strw=0,slide_sunw=0;
extern int SLIDEEQ,SLIDETRAJ,SLIDEALL,SLIDESEP,SLIDESTR,SLIDESUN;
extern int SlideEqQuiet;
extern int PAR_FOL,SHOOT,STORFLAG,POIMAP,DelayFlag,EVEC_ITER,METHOD;
extern double TRANS,BOUND,EVEC_ERR,NEWT_ERR;
static double slide_eq_x[MAXODE+1];   /* the last equilibrium we found */
static int slide_eq_have=0;
#define SLIDE_ROWH (3*(DCURYs+2)+2)

extern BC_STRUCT my_bc[MAXODE];

Window make_window();
BoxList *HotBox;
int HotBoxItem=-1;
BoxList ICBox;
BoxList ParamBox;
BoxList DelayBox;
BoxList BCBox;

int BoxMode;

double atof();

extern char this_file[100];

#define SB_DIM 5
#define SB_SPC 2
/* scroll-list gadget */

void create_scroll_list(Window base,int x,int y,int width, 
		   int height,SCROLL_LIST *sl)
{

int tst=(DCURYs+3)+2*(SB_DIM+SB_SPC);
if(height<tst)height=tst;

sl->n=0;
sl->n0=0;
sl->pos=0;
sl->v=NULL;
sl->twid=width;
sl->text=make_window(base,x,y,width,height,1);
sl->up=make_window(base,x+width+SB_SPC,y,SB_DIM,SB_DIM,1);
sl->side=make_window(base,x+width+SB_SPC,y+SB_DIM+SB_SPC,
SB_DIM,height-2*(SB_DIM+SB_SPC),1);
sl->down=make_window(base,x+width+SB_SPC,y+height-2*SB_DIM-SB_SPC,
		     SB_DIM,SB_DIM,1);
sl->npos=height-2*(SB_DIM+SB_SPC);
sl->max=height/(DCURYs+3);  
}


void free_scroll_list(SCROLL_LIST *sl)
{
 int n=sl->n;
 int i;
 for(i=0;i<n;i++)free(sl->v[i]);
 free(sl->v);
 sl->v=NULL;
 sl->n=0;
}

void add_scroll_item(char *v,SCROLL_LIST *sl)
{
  int n=sl->n;
  int m=strlen(v);
  sl->v=(char **)realloc((void *)sl->v,(n+1)*sizeof(char *));
  sl->v[n]=(char *)malloc((m+1));
  strcpy(sl->v[n],v);
  sl->n=n+1;
}

int expose_scroll_list(Window w,SCROLL_LIST sl)
{
  int i;
  if(w==sl.up){
    XClearWindow(display,w);
    XDrawLine(display,w,small_gc,0,SB_DIM,SB_DIM/2,0);
    XDrawLine(display,w,small_gc,SB_DIM,SB_DIM,SB_DIM/2,0);
    return 1;
  }
  if(w==sl.down){
    XClearWindow(display,w);
    XDrawLine(display,w,small_gc,0,0,SB_DIM/2,SB_DIM);
    XDrawLine(display,w,small_gc,SB_DIM,0,SB_DIM/2,SB_DIM);
    return 1;
  }
  if(w==sl.side){
    XClearWindow(display,w);
    for(i=0;i<4;i++)
       XDrawLine(display,w,small_gc,0,sl.npos+i,SB_DIM,sl.npos+i);
    return 1;
  }
  if(w==sl.text){
    redraw_scroll_list(sl);
    return 1;
  }
  return(0);
}

void redraw_scroll_list(SCROLL_LIST sl)
{
 int i,n=sl.n,j;
 int y;
 if(n==0)return; /* nothing there */
 XClearWindow(display,sl.text);
 for(i=0;i<sl.max;i++){
  j=i+sl.n0;
  if(j<n){
    XDrawString(display,sl.text,small_gc,0,CURY_OFFs+i*(DCURYs+3),
		sl.v[j],strlen(sl.v[j]));
    if(j==sl.ihot){
        y=CURY_OFFs+(i+1)*(DCURYs+3)-3;
       XDrawLine(display,sl.text,small_gc,0,y,sl.twid,y);
       XDrawLine(display,sl.text,small_gc,0,y+1,sl.twid,y+1);
    }
  }
 }
}
void c_hints()
{
  int i,index;
  plintf("#include <math.h>\n\n extern double constants[]; \n");
  plintf("main(argc,argv)\n char **argv; \n int argc;\n{\n do_main(argc,argv);\n }\n");

  plintf("/* defines for %s  */ \n",this_file);
  for(i=0;i<NUPAR;i++){
    index=get_param_index(upar_names[i]);
    plintf("#define %s constants[%d]\n",upar_names[i],index);
  }
  for(i=0;i<NODE;i++){
    plintf("#define %s y[%d]\n",uvar_names[i],i);
    plintf("#define %sDOT ydot[%d]\n",uvar_names[i],i);
  }
  for(i=NODE;i<NEQ;i++)
    plintf("#define %s y[%d]\n",uvar_names[i],i);
  plintf("my_rhs(t,y,ydot,neq)\n double t,*y,*ydot; \n int neq;\n{\n  }\n");
  plintf("set_fix_rhs(t,y,neq)\n double y,*y;\n int neq;\n{\n }\n");
  plintf("extra(y,t,nod,neq)\n double t,*y; \n int nod,neq;\n{\n  }\n");

}
/* CLONE */
void clone_ode()
{
  int i,j,x,y;
  FILE *fp;
  char clone[256];
  
  char *s;
  time_t ttt;
  double z;
  clone[0]=0;
  if(!file_selector("Clone ODE file",clone,"*.ode"))return;
  if((fp=fopen(clone,"w"))==NULL){
      err_msg(" Cant open clone file");
      return;
    }
  ttt=time(0);
  fprintf(fp,"# clone of %s on %s",this_file,ctime(&ttt));
  for(i=0;i<NLINES;i++){
    s=save_eqn[i];
    
    if(s[0]=='p'||s[0]=='P'||s[0]=='b'||s[0]=='B'){
      x=find_char(s,"'",0,&j);
      y=find_char(s,"=",0,&j);

      if(x!=0||y!=0){
	fprintf(fp,"# original\n# %s\n",s);
	continue;
      }
    }
    if(strncasecmp("done",s,4)==0)continue;
    fprintf(fp,"%s\n",s);
  }
  fprintf(fp,"# Cloned parameters etc here\n");
  /* now we do parameters boundary conds and ICs */
  j=0;
  fprintf(fp,"init ");
  for(i=0;i<(NODE+NMarkov);i++){
    if(j==8){
      fprintf(fp,"\ninit ");
      j=0;
    }
    
    fprintf(fp,"%s=%g ",uvar_names[i],last_ic[i]);
    j++;
  }
  fprintf(fp,"\n");

  /* BDRY conds */
  if(my_bc[0].string[0]!='0'){
    for(i=0;i<NODE;i++)
      fprintf(fp,"bdry %s\n",my_bc[i].string);
  }
  j=0;
  if(NUPAR>0){
    
    fprintf(fp,"par ");
    for(i=0;i<NUPAR;i++){
      if(j==8){
	fprintf(fp,"\npar ");
      j=0;
    }
      get_val(upar_names[i],&z); 
      fprintf(fp,"%s=%g ",upar_names[i],z);
    j++;
    }
  }
    fprintf(fp,"\n");
  fprintf(fp,"done \n");
  fclose(fp);
}
    

    
int find_user_name(type,oname)
int type;
char *oname;
{
 char name[25];
 int j=0,k=0,i=-1;
 for(j=0;j<strlen(oname);j++){
 if(!isspace(oname[j])){name[k]=oname[j];k++;}
}
 name[k]=0;
  
 
 for(i=0;i<NUPAR;i++)
         if((type==PARAMBOX)&&(strcasecmp(upar_names[i],name)==0))break;
 if(i<NUPAR)return(i);
 for(i=0;i<NEQ;i++)
	 if((type==ICBOX)&&(strcasecmp(uvar_names[i],name)==0))break;	
   if(i<NEQ)return(i);
	return(-1);
 }

int init_slider_rows(void)
{
  int i,last=0;
  for(i=0;i<MAX_PAR_SLIDERS;i++)
    if(notAlreadySet.SLIDERN[i]==0)last=i;
  n_slide_rows=last/SLIDERS_PER_ROW+1;
  return n_slide_rows;
}

int slider_rows(void)
{
  return n_slide_rows;
}

int slider_extra_height(void)
{
  return (n_slide_rows-1)*SLIDE_ROWH;
}

/* narrowest main window that still shows every slider column and the +/- */
int slider_min_width(void)
{
  return 10+(36*(SLIDERS_PER_ROW-1)+32+16)*DCURXs+32;
}

/* (re)position every slider.  h is the y of the bottom row; earlier rows
   stack above it.  Rows that are not showing are unmapped. */
/* How wide each slider box is and how far apart they sit.  When the window
   is wide enough this is the classic layout (boxes 32 characters wide, every
   36 characters).  When it is narrower the boxes squeeze together, down to a
   minimum, so that all the columns and the +/- stay on screen whatever width
   the window manager gave us. */
static void slide_geometry(int *pitch,int *cw)
{
  int btn=10*DCURXs+50;                 /* room for the +/-, eq/tr, all/sep and str buttons */
  int avail=SCALEX-10-btn;
  int cwmin=24*DCURXs+8;
  int p=avail/SLIDERS_PER_ROW,w;
  if(p>=36*DCURXs){p=36*DCURXs;w=32*DCURXs;}
  else {
    w=p-2*DCURXs;
    if(w>32*DCURXs)w=32*DCURXs;
    if(w<cwmin){w=cwmin;p=w+2*DCURXs;}
  }
  *pitch=p;
  *cw=w;
}

/* put the pieces inside one slider box where they belong for width cw */
static void layout_slider_children(PAR_SLIDER *p,int cw)
{
  int xs=(cw-p->l)/2;
  XMoveResizeWindow(display,p->top,2,2,cw-6,DCURYs);
  XMoveWindow(display,p->slide,xs,DCURYs+5);
  XMoveWindow(display,p->go,xs+p->l+4,DCURYs+5);
  XMoveWindow(display,p->right,cw-12*DCURXs-4,2*DCURYs+3);
}

/* (re)position every slider.  h is the y of the bottom row; earlier rows
   stack above it.  Rows that are not showing are unmapped. */
static void place_slide_windows(int h)
{
  int i,row,col,y,bx,pitch,cw;
  slide_geometry(&pitch,&cw);
  for(i=0;i<MAX_PAR_SLIDERS;i++){
    row=i/SLIDERS_PER_ROW;
    col=i%SLIDERS_PER_ROW;
    y=h-(n_slide_rows-1-row)*SLIDE_ROWH;
    XMoveResizeWindow(display,my_par_slide[i].main,10+pitch*col,
		      y,cw,3*(DCURYs+2));
    layout_slider_children(&my_par_slide[i],cw);
    if(row<n_slide_rows)
      XMapWindow(display,my_par_slide[i].main);
    else
      XUnmapWindow(display,my_par_slide[i].main);
  }
  if(slide_plus==0)return;
  bx=10+pitch*(SLIDERS_PER_ROW-1)+cw+4;
  XMoveWindow(display,slide_plus,bx,h+2);
  XMoveWindow(display,slide_minus,bx,h+DCURYs+6);
  if(slide_eqw!=0){
    int bx2=bx+2*DCURXs+10;
    XMoveWindow(display,slide_eqw,bx2,h+2);
    XMoveWindow(display,slide_trw,bx2,h+DCURYs+6);
    XMoveWindow(display,slide_allw,bx2+2*DCURXs+10,h+2);
    XMoveWindow(display,slide_sepw,bx2+2*DCURXs+10,h+DCURYs+6);
    XMoveWindow(display,slide_strw,bx2+5*DCURXs+20,h+2);
    XMoveWindow(display,slide_sunw,bx2+5*DCURXs+20,h+DCURYs+6);
  }
  if(n_slide_rows<MAX_SLIDER_ROWS)
    XMapWindow(display,slide_plus);
  else
    XUnmapWindow(display,slide_plus);
  if(n_slide_rows>1)
    XMapWindow(display,slide_minus);
  else
    XUnmapWindow(display,slide_minus);
}

void create_par_sliders(base,x0,h0)
     Window base;
     int x0,h0;
{
  int i;
  for(i=0;i<MAX_PAR_SLIDERS;i++)
    make_par_slider(base,x0+10+(i%SLIDERS_PER_ROW)*36*DCURXs,h0,100,i);
  slide_plus=make_window(base,0,0,2*DCURXs+4,DCURYs+2,1);
  slide_minus=make_window(base,0,0,2*DCURXs+4,DCURYs+2,1);
  slide_eqw=make_window(base,0,0,2*DCURXs+6,DCURYs+2,1);
  slide_trw=make_window(base,0,0,2*DCURXs+6,DCURYs+2,1);
  slide_allw=make_window(base,0,0,3*DCURXs+6,DCURYs+2,1);
  slide_sepw=make_window(base,0,0,3*DCURXs+6,DCURYs+2,1);
  slide_strw=make_window(base,0,0,3*DCURXs+6,DCURYs+2,1);
  slide_sunw=make_window(base,0,0,3*DCURXs+6,DCURYs+2,1);
  place_slide_windows(h0);
}

/* the + / - buttons: add or remove a row of sliders.  The plot gives up
   (or gets back) the room, and the window grows when a row is added. */
void slider_change_rows(int delta)
{
  int nr=n_slide_rows+delta;
  if(nr<1||nr>MAX_SLIDER_ROWS)return;
  n_slide_rows=nr;
  slider_relayout();
  if(delta>0)
    XResizeWindow(display,main_win,SCALEX,SCALEY+SLIDE_ROWH);
}

void resize_par_slides(h)
     int h;
{
  place_slide_windows(h);
}

/* find a parameter or variable by name; fills in type, index, its current
   value and its name spelled the way the model spells it */
static int slide_lookup(char *name,int *type,int *idx,double *val,char *canon)
{
  int k;
  k=find_user_name(PARAMBOX,name);
  if(k>=0){
    *type=PARAMBOX;
    *idx=k;
    get_val(upar_names[k],val);
    strcpy(canon,upar_names[k]);
    return 1;
  }
  k=find_user_name(ICBOX,name);
  if(k>=0&&k<NODE+NMarkov){
    *type=ICBOX;
    *idx=k;
    *val=last_ic[k];
    strcpy(canon,uvar_names[k]);
    return 1;
  }
  return 0;
}

/* a range that contains val, for a parameter we know nothing else about */
static void slide_default_range(double val,double *lo,double *hi)
{
  if(val>0){*lo=0.0;*hi=2.0*val;}
  else if(val<0){*lo=2.0*val;*hi=0.0;}
  else {*lo=-1.0;*hi=1.0;}
}

/* The equilibrium switch is for flows.  It is not offered for delay
   equations (different code) or for maps (METHOD 0), where the manifolds
   take far too long to recompute at every step of a drag. */
static int slide_eq_available(void)
{
  return (DelayFlag==0&&METHOD!=0);
}

/* "all" needs a flow with exactly two variables (it uses the nullclines'
   planar geometry); everywhere else eq follows a single equilibrium */
static int slide_all_available(void)
{
  return (slide_eq_available()&&NODE==2&&NMarkov==0);
}

/* a small on/off button: filled in when on */
static void draw_slide_toggle(Window w,char *label,int on)
{
  XSetWindowBackground(display,w,on?MyForeColor:MyBackColor);
  XClearWindow(display,w);
  XSetForeground(display,small_gc,on?MyBackColor:MyForeColor);
  XDrawString(display,w,small_gc,3,CURY_OFFs,label,strlen(label));
  XSetForeground(display,small_gc,MyForeColor);
}

/* Find the equilibrium for the current parameters and draw its stable and
   unstable manifolds, the way Sing pts does, but with no questions asked and
   no error boxes.  It starts from the equilibrium found last time so that it
   follows the same branch while the slider moves; if that fails it tries the
   initial conditions. */
static void slide_equilibrium(void)
{
  double xg[MAXODE+1];
  int ierr=1,ok=0,i;
  int oldfol=PAR_FOL,oldshoot=SHOOT,oldstor=STORFLAG,oldpoi=POIMAP;
  double oldtrans=TRANS;
  float stab=0.0;
  char msg[256],tmp[64];

  evaluate_derived();
  redo_all_fun_tables();
  if(SLIDEALL&&slide_all_available()){
    /* every equilibrium in the plot window (planar flows) */
    int ns,nsd,nu,count;
    char *why="";
    count=all_equilibria_2d(1,SLIDESEP,SLIDESTR,SLIDESUN,&ns,&nsd,&nu,&why);
    if(count<0)
      bottom_msg(2,why);
    else if(count==0)
      bottom_msg(2,"No equilibria in the plot window");
    else {
      sprintf(msg,"%d equilibria: %d stable, %d saddle, %d unstable",
              count,ns,nsd,nu);
      bottom_msg(2,msg);
    }
    return;
  }
  SlideEqQuiet=1;
  PAR_FOL=1;      /* no prompts; draw the invariant sets */
  SHOOT=1;
  STORFLAG=0;
  POIMAP=0;
  TRANS=0.0;
  if(slide_eq_have){
    for(i=0;i<NODE;i++)xg[i]=slide_eq_x[i];
    do_sing(xg,NEWT_ERR,EVEC_ERR,BOUND,EVEC_ITER,NODE,&ierr,&stab);
    ok=(ierr==0);
  }
  if(!ok){
    get_ic(2,xg);
    do_sing(xg,NEWT_ERR,EVEC_ERR,BOUND,EVEC_ITER,NODE,&ierr,&stab);
    ok=(ierr==0);
  }
  SlideEqQuiet=0;
  PAR_FOL=oldfol;
  SHOOT=oldshoot;
  STORFLAG=oldstor;
  POIMAP=oldpoi;
  TRANS=oldtrans;
  if(ok){
    for(i=0;i<NODE;i++)slide_eq_x[i]=xg[i];
    slide_eq_have=1;
    strcpy(msg,"Equilibrium:");
    for(i=0;i<NODE&&i<4;i++){
      sprintf(tmp," %s=%.5g",uvar_names[i],xg[i]);
      strcat(msg,tmp);
    }
    sprintf(tmp,"   (%d unstable)",(int)stab);
    strcat(msg,tmp);
    bottom_msg(2,msg);
  }
  else {
    slide_eq_have=0;
    bottom_msg(2,"No equilibrium found for these parameters");
  }
}

/* redraw the plot for the slider's new setting.  With the eq switch on (and a
   parameter, not a variable, on the slider) this is the equilibrium and its
   manifolds, and the trajectory only if the tr switch is on too. */
static void slide_update_plot(int use_eq)
{
  int sp=SuppressBounds;
  clr_all_scrns();
  redraw_dfield();
  create_new_cline();
  draw_label(draw_win);
  SuppressBounds=1;
  if(use_eq){
    if(SLIDETRAJ)run_now();
    slide_equilibrium();
  }
  else {
    if(SLIDEEQ&&slide_eq_available())  /* eq is on but this is a variable slider: say why */
      bottom_msg(2,"Variable slider: trajectory only");
    run_now();
  }
  SuppressBounds=sp;
  map_overlay_redraw();
}

static void slide_toggle(int which)
{
  if(which==0){
    if(!slide_eq_available()){
      SLIDEEQ=0;   /* e.g. preset with @ SLIDEEQ=1: it never applied */
      if(DelayFlag)
        bottom_msg(2,"Slider equilibria are not available for delay equations");
      else
        bottom_msg(2,"Slider equilibria are not available for maps (the manifolds take too long)");
      return;
    }
    SLIDEEQ=1-SLIDEEQ;
    slide_eq_have=0;
  }
  else if(which==1)
    SLIDETRAJ=1-SLIDETRAJ;
  else if(which==2){
    if(!slide_all_available()){
      SLIDEALL=0;
      bottom_msg(2,"'all' needs a flow with exactly two variables");
      return;
    }
    SLIDEALL=1-SLIDEALL;
  }
  else if(which==3)
    SLIDESEP=1-SLIDESEP;
  else if(which==4){   /* strong stable manifolds of stable nodes (with all) */
    if(!slide_all_available()){
      SLIDESTR=0;
      bottom_msg(2,"'str' needs a flow with exactly two variables");
      return;
    }
    SLIDESTR=1-SLIDESTR;
  }
  else {   /* 5: strong unstable manifolds of unstable nodes (with all) */
    if(!slide_all_available()){
      SLIDESUN=0;
      bottom_msg(2,"'sun' needs a flow with exactly two variables");
      return;
    }
    SLIDESUN=1-SLIDESUN;
  }
  draw_slide_toggle(slide_eqw,"eq",SLIDEEQ&&slide_eq_available());
  draw_slide_toggle(slide_trw,"tr",SLIDETRAJ);
  draw_slide_toggle(slide_allw,"all",SLIDEALL&&slide_all_available());
  draw_slide_toggle(slide_sepw,"sep",SLIDESEP);
  draw_slide_toggle(slide_strw,"str",SLIDESTR&&slide_all_available());
  draw_slide_toggle(slide_sunw,"sun",SLIDESUN&&slide_all_available());
  if(which==1&&!SLIDEEQ)return;   /* tr only matters when eq is on */
  if(which>=2&&!SLIDEEQ)return;   /* so do all and sep */
  slide_update_plot(SLIDEEQ&&slide_eq_available());
}

void slide_button_press(w)
     Window w;

{
  int i;
  if(w==slide_eqw){slide_toggle(0);return;}
  if(w==slide_trw){slide_toggle(1);return;}
  if(w==slide_allw){slide_toggle(2);return;}
  if(w==slide_sepw){slide_toggle(3);return;}
  if(w==slide_strw){slide_toggle(4);return;}
  if(w==slide_sunw){slide_toggle(5);return;}
  if(w==slide_plus){slider_change_rows(1);return;}
  if(w==slide_minus){slider_change_rows(-1);return;}
  for(i=0;i<MAX_PAR_SLIDERS;i++)
    do_slide_button(w,&my_par_slide[i]);
}

/* Clicking a name in the Par or IC window attaches that parameter/variable
   to the first free slider, as if it had been picked in the slider's own
   dialog.  If every showing slider is taken a new row is added.  If the name
   is already on a slider, that slider is flashed instead. */
void attach_slider(int type,int index)
{
  int i,k=-1;
  double val,lo,hi;
  PAR_SLIDER *p;
  char *name;
  if(type==PARAMBOX){
    if(index<0||index>=NUPAR)return;
    name=upar_names[index];
    get_val(name,&val);
  }
  else if(type==ICBOX){
    if(index<0||index>=NODE+NMarkov)return;
    name=uvar_names[index];
    val=last_ic[index];
  }
  else return;

  /* already there?  then just point at it */
  for(i=0;i<MAX_PAR_SLIDERS;i++){
    p=&my_par_slide[i];
    if(p->use&&p->type==type&&p->index==index){
      XSetWindowBorderWidth(display,p->main,4);
      XFlush(display);
      waitasec(300);
      XSetWindowBorderWidth(display,p->main,1);
      XFlush(display);
      return;
    }
  }

  /* first free slider among the rows that are showing */
  for(i=0;i<n_slide_rows*SLIDERS_PER_ROW;i++)
    if(my_par_slide[i].use==0){k=i;break;}
  if(k<0){
    if(n_slide_rows>=MAX_SLIDER_ROWS){
      err_msg("All sliders are in use");
      return;
    }
    k=n_slide_rows*SLIDERS_PER_ROW;   /* first slider of the new row */
    slider_change_rows(1);
  }
  p=&my_par_slide[k];
  p->type=type;
  p->index=index;
  strcpy(p->parname,name);
  p->val=val;
  slide_default_range(val,&lo,&hi);
  p->lo=lo;
  p->hi=hi;
  p->use=1;
  set_slide_pos(p);
  redraw_slide(p);
}

/* While the "Set Sliders" form is up, this runs as the person leaves the
   Par/Var field.  If the name is new, the value is filled in from the
   model right away and Low/High are set to a range around it. */
static char slide_hook_last[64];

static void slide_field_hook(int field,int n,char values[][MAX_LEN_SBOX])
{
  int type,idx;
  double val,lo,hi;
  char canon[20];
  if(field!=0||n<4)return;
  if(strcmp(values[0],slide_hook_last)==0)return;
  strncpy(slide_hook_last,values[0],63);
  slide_hook_last[63]=0;
  if(!slide_lookup(values[0],&type,&idx,&val,canon))return;
  strcpy(values[0],canon);
  strcpy(slide_hook_last,canon);
  sprintf(values[1],"%.16g",val);
  slide_default_range(val,&lo,&hi);
  sprintf(values[2],"%.8g",lo);
  sprintf(values[3],"%.8g",hi);
}

void do_slide_button(w,p)
     Window w;
     PAR_SLIDER *p;

{
  static char *n[]={"*3Par/Var","Value","Low","High"};
  char values[4][MAX_LEN_SBOX];
  char canon[20];
  int status,type,idx;
  double lo,hi,val,cur;
  if(w==p->go&&p->use==1)
    run_now();


  if(w!=p->top)return;
  strcpy(values[0],p->parname);
  if(p->use){  /* show what the model has right now */
    if(p->type==ICBOX)cur=last_ic[p->index];
    else get_val(p->parname,&cur);
    p->val=cur;
  }
  sprintf(values[1],"%.16g",p->val);
  sprintf(values[2],"%.16g",p->lo);
  sprintf(values[3],"%.16g",p->hi);
  strncpy(slide_hook_last,p->use?p->parname:"",63);
  slide_hook_last[63]=0;
  sbox_field_hook=slide_field_hook;
  status=do_string_box(4,4,1,"Set Sliders",n,values,35);
  sbox_field_hook=NULL;
  if(status==0)return;
  if(strlen(values[0])==0){ /* empty string cancels */
    p->use=0;
    redraw_slide(p);
    return;
  }
  if(!slide_lookup(values[0],&type,&idx,&cur,canon)){
    err_msg("Not a parameter or variable !");
    return;
  }
  p->type=type;
  p->index=idx;
  lo=atof(values[2]);
  hi=atof(values[3]);
  val=atof(values[1]);
  if(val<lo||val>hi||hi<=lo){
    err_msg(" low <= value <= high ");
    return;
  }
  p->val=val;
  p->hi=hi;
  p->lo=lo;
  strcpy(p->parname,canon);
  set_val(p->parname,val);
  if(p->type==ICBOX)
    last_ic[p->index]=val;
  redraw_params();
  redraw_ics();  
  p->use=1;
  set_slide_pos(p);
  redraw_slide(p);
}


void expose_selector(w)
Window w;
{
display_file_sel(filesel,w);
}

/* this is rather lazy and slow but hey it works */

void redraw_directory()
{
XClearWindow(display,filesel.dir);
expose_selector(filesel.dir);
}

void redraw_file_list()
{
  int i;
  for(i=0;i<filesel.nwin;i++){
    XClearWindow(display,filesel.w[i]);
    expose_selector(filesel.w[i]);
  }
}

void redraw_fs_text(string,w,flag)
char *string;
Window w;
int flag;
{
 XClearWindow(display,w);
 filesel.off=0;
 if(flag)filesel.pos=strlen(string);
  XDrawString(display,w,small_gc,0,CURY_OFF,string,strlen(string));
  if(flag)put_edit_cursor(w,DCURXs*strlen(string));
}


void display_file_sel(f,w)
Window w;
FILESEL f;
{   

    int i,i0;
    Window root;
    int xloc;
    int yloc;
   
    unsigned int cwid;
    unsigned int chgt;
    unsigned int cbwid;
    unsigned int cdepth;
    
    XGetGeometry(display,f.base,&root,&xloc,&yloc,&cwid,&chgt,&cbwid,&cdepth);
    XResizeWindow(display,f.wild,cwid-7*DCURXs-5,DCURYs);
    XResizeWindow(display,f.file,cwid-7*DCURXs-5,DCURYs);
    for(i=0;i<f.nwin;i++)
    {
        XResizeWindow(display,f.w[i],cwid-6*DCURXs-10,DCURYs);
    }
    int hgt=DCURYs+4;
    XMoveResizeWindow(display,f.ok,cwid/2-7*DCURXs-3,chgt-hgt,7*DCURXs,DCURYs);
    XMoveResizeWindow(display,f.cancel,cwid/2+3,chgt-hgt,7*DCURXs,DCURYs);
 
 
 
 char t[256]; 
 if(f.here!=1)return;
 if(f.ok==w)XDrawString(display,w,small_gc,5,CURY_OFFs,"OK",2);
  if(f.cancel==w)XDrawString(display,w,small_gc,5,CURY_OFFs,"Cancel",6);
 if(f.up==w)
 {
 	/*XDrawString(display,w,small_gc,5+DCURX/2,CURY_OFFs,"^",1);
	*/
 }
 if(f.dn==w)
 {
 	/*XDrawString(display,w,small_gc,5+DCURX/2,CURY_OFFs,"vv",1);
	*/
 }
 if(f.pgup==w)
 {
 	/*XDrawString(display,w,small_gc,5,CURY_OFFs,"^^",2);
	*/
 }
 if(f.pgdn==w)
 {
	/* XDrawString(display,w,small_gc,5,CURY_OFFs,"vv",2);
	*/
 }
 if(f.file==w){XClearWindow(display,w);
  XDrawString(display,w,small_gc,2,CURY_OFFs,
	     f.filetxt,strlen(f.filetxt));}
 if(f.wild==w){XClearWindow(display,w);
 XDrawString(display,w,small_gc,2,
	     CURY_OFFs,f.wildtxt,strlen(f.wildtxt));}
 if(f.fw==w)XDrawString(display,w,small_gc,5,
			  CURY_OFFs,"File: ",6);
 if(f.ww==w)XDrawString(display,w,small_gc,5,
			  CURY_OFFs,"Wild: ",6);
 if(f.dir==w){
      sprintf(t," %s",f.title);
      XDrawString(display,w,small_gc,0,CURY_OFFs,t,strlen(t));
      XTextProperty windowName;
      sprintf(t,"%s - %s",f.wildtxt,cur_dir);
      char *nameit[]={t};
      XStringListToTextProperty(nameit,1,&windowName);
      XSetWMName(display,f.base,&windowName);
 }
 for(i=0;i<f.nwin;i++){
   if(w==f.w[i]){
     i0=i+f.n0;
     if(i0>=f.n)XDrawString(display,w,small_gc,5,CURY_OFFs," ",1);
     else {
       if(i0<my_ff.ndirs)
	 sprintf(t,"<>%s",my_ff.dirnames[i0]);
       else
	 sprintf(t,"%s",my_ff.filenames[i0-my_ff.ndirs]);
       XDrawString(display,w,small_gc,5,CURY_OFFs,t,strlen(t));
     }
   }
 }
}

void new_wild()
{
  free_finfo(&my_ff); /* delete the old file info */
  filesel.n0=0; /* back to the top of the list */
  get_fileinfo(filesel.wildtxt,cur_dir,&my_ff);
  filesel.n=my_ff.ndirs+my_ff.nfiles;
  redraw_file_list();
  XFlush(display);
}

void fs_scroll(i)
int i;
{
 int n0=filesel.n0;
 int new,nend;
 int nw=filesel.nwin,n=filesel.n;
 if(n<=nw)return;
 new=n0-i; 
 nend=new+nw;
 if(new<0)new=0;
 if(nend>n)new=n-nw;
 filesel.n0=new;
 redraw_file_list();
}


int button_selector(w)
Window w;
{
 int i,i0;
 int k,n=filesel.n;
 if(w==filesel.ok)return 1;
 if(w==filesel.cancel)return 2;
 if(w==filesel.up)fs_scroll(1);
 if(w==filesel.dn)fs_scroll(-1);
 if(w==filesel.pgup)fs_scroll(filesel.nwin);
 if(w==filesel.pgdn)fs_scroll(-filesel.nwin);
 if(w==filesel.home)
 {
      
      char* HOMEDIR = getenv("HOME");
      if ((HOMEDIR == NULL) || (strlen(HOMEDIR)==0))
      {	
        plintf("User's HOME environment variable not set.\n");
      	return 0;
      }
      change_directory(HOMEDIR); 
      
      get_directory(cur_dir);
      redraw_directory();
      free_finfo(&my_ff); /* delete the old file info */
      filesel.n0=0; /* back to the top of the list */
      get_fileinfo(filesel.wildtxt,cur_dir,&my_ff);
      filesel.n=my_ff.ndirs+my_ff.nfiles;

      strcpy(filesel.filetxt,cur_dir);
      
      int m = strlen(filesel.filetxt);
      if (filesel.filetxt[m-1] != '/')
      {
	      strcat(filesel.filetxt,"/");
      }
      
      
      
      redraw_fs_text(filesel.filetxt,filesel.file,1);
      redraw_file_list();
      XFlush(display);

      return 0;
 }
 if(w==filesel.start)
 {
      
      char* START = getenv("XPPSTART");
    
      if ((START == NULL) || (strlen(START)==0))
      {
      	plintf("User's XPPSTART environment variable not set.\n");
	return 0;
      }
      
      change_directory(START); 
   
      get_directory(cur_dir);
      redraw_directory();
      free_finfo(&my_ff); /* delete the old file info */
      filesel.n0=0; /* back to the top of the list */
      get_fileinfo(filesel.wildtxt,cur_dir,&my_ff);
      filesel.n=my_ff.ndirs+my_ff.nfiles;

      strcpy(filesel.filetxt,cur_dir);
      
      int m = strlen(filesel.filetxt);
      if (filesel.filetxt[m-1] != '/')
      {
	      strcat(filesel.filetxt,"/");
      }
      
      
      
      redraw_fs_text(filesel.filetxt,filesel.file,1);
      redraw_file_list();
      XFlush(display);

      return 0;}
 if(w==filesel.file) { /* selected the file text */
    if(filesel.hot!=HOTFILE)filesel.pos=strlen(filesel.filetxt);

       filesel.hot=HOTFILE;
        redraw_fs_text(filesel.filetxt,filesel.file,1);
	redraw_fs_text(filesel.wildtxt,filesel.wild,0);
    /* set up text stuff */
    return 0;
   }
   if(w==filesel.wild){ 
      if(filesel.hot!=HOTWILD)filesel.pos=strlen(filesel.wildtxt);
       filesel.hot=HOTWILD;
       redraw_fs_text(filesel.filetxt,filesel.file,0);
	redraw_fs_text(filesel.wildtxt,filesel.wild,1);
   return 0;
   }
 i0=-1; 
 for(i=0;i<filesel.nwin;i++)
  if(w==filesel.w[i])i0=i;
 if(i0>-1){ /* clicked on a file or directory */
   k=i0+filesel.n0;
   if(k<my_ff.ndirs){ /* it is a directory so we should reset */
      change_directory(my_ff.dirnames[k]);
      get_directory(cur_dir);
      redraw_directory();
      free_finfo(&my_ff); /* delete the old file info */
      filesel.n0=0; /* back to the top of the list */
      get_fileinfo(filesel.wildtxt,cur_dir,&my_ff);
      filesel.n=my_ff.ndirs+my_ff.nfiles;

      strcpy(filesel.filetxt,cur_dir);
      
      int m = strlen(filesel.filetxt);
      if (filesel.filetxt[m-1] != '/')
      {
	      strcat(filesel.filetxt,"/");
      }
      
      
      
      redraw_fs_text(filesel.filetxt,filesel.file,1);
      redraw_file_list();
      XFlush(display);

      return 0;
   }
   if(k<n){
     k=k-my_ff.ndirs;
     strcpy(filesel.filetxt,my_ff.filenames[k]);
     return 1; /* got a file */
   }
   

   
 }
 return 0;
}

void crossing_selector(w,c)
     Window w;
     int c;
{
  int t1=1,t2=2,i;
  if(c==1){t1=0;t2=1;}
  for(i=0;i<filesel.nwin;i++){
    if(w==filesel.w[i]){
      XSetWindowBorderWidth(display,w,t1);
      return;
    }
  }
  if(w==filesel.ok||w==filesel.cancel||w==filesel.pgup||w==filesel.pgdn||
     w==filesel.up||w==filesel.dn||w==filesel.file||w==filesel.wild||
     w==filesel.home||w==filesel.start)
    XSetWindowBorderWidth(display,w,t2);
}
 
int do_file_select_events()
{
 int done;
 XEvent ev;
 /* plintf("Xup=%d\n",Xup); */
 while(1){
   xpp_next_event(&ev);
   switch(ev.type){
   case ConfigureNotify:
   case Expose:
   case MapNotify:
     if(Xup)do_expose(ev);  
     expose_selector(ev.xany.window);
     break;
   case ButtonPress:
     done=button_selector(ev.xbutton.window);
     if(done==1)return 1; /* OK made a selection */
     if(done==2)return 0; /* canceled the whole thing */
     break;
   case EnterNotify:
     crossing_selector(ev.xcrossing.window,0);
     break;
   case LeaveNotify:
     crossing_selector(ev.xcrossing.window,1);
     break;
   case KeyPress:
    done=selector_key(ev);
    if(done==2)return 0;
    if(done==1)return 1;
     break;
   }
 }
 
} 


void create_file_selector(title,file,wild)
 char *title;
 char *wild,*file;
{
 int n=my_ff.ndirs+my_ff.nfiles;
 int nwin=FILESELNWIN;
 /*int wid,hgt,i;
 */
 int hgt,i;
 int width,height;
 
 Window base;
 XTextProperty winname;
 XSizeHints size_hints;
 filesel.n=n;
 filesel.n0=0;
 filesel.nwin=nwin;
 strcpy(filesel.title,title);
 strcpy(filesel.wildtxt,wild);
 strcpy(filesel.filetxt,file);
 width=80*DCURXs;
 /*wid=30*DCURXs;*/
 hgt=DCURYs+4;
 height=(5+nwin)*hgt;
 filesel.minwid=width;
 filesel.minhgt=height;
 /* plintf("Title=%s\n",title); */
 /* printf("Here now 23!\n");*/
 base=make_plain_window(RootWindow(display,screen),0,0,width,height,4);
 /* printf("Here now 23!\n"); */
 filesel.base=base;
 XStringListToTextProperty(&title,1,&winname);
 size_hints.flags=PPosition|PSize|PMinSize;
 size_hints.x=0;
 size_hints.y=0;
 size_hints.width=width;
 size_hints.height=height;
 size_hints.min_width=width;
 size_hints.min_height=height;
 size_hints.max_width=width; 
 size_hints.max_height=height; 
 
 make_icon((char*)filebrowse_bits,filebrowse_width,filebrowse_height,base);
 
 XClassHint class_hints;
 class_hints.res_name="";
 class_hints.res_class="";

 
 XSetWMProperties(display,base,&winname,NULL,NULL,0,&size_hints,NULL,&class_hints);
 
 /*
 filesel.up=make_button(base,DCURXs,2+4*hgt,3*DCURXs+5,DCURYs,1);
 filesel.dn=make_button(base,DCURXs,2+5*hgt,3*DCURXs+5,DCURYs,1);
 filesel.pgup=make_plain_window(base,DCURXs,2+7*hgt,3*DCURXs+5,DCURYs,1);
 filesel.pgdn=make_button(base,DCURXs,2+8*hgt,3*DCURXs+5,DCURYs,1);
 */
 
 filesel.up=make_icon_window(base,DCURXs,2+3*hgt+72+15,32,24,1,0,0,lineup_bits);
 filesel.dn=make_icon_window(base,DCURXs,2+3*hgt+96+18,32,24,1,0,0,linedn_bits);
 filesel.pgup=make_icon_window(base,DCURXs,2+3*hgt+48+12,32,24,1,0,0,pageup_bits);
 filesel.pgdn=make_icon_window(base,DCURXs,2+3*hgt+120+21,32,24,1,0,0,pagedn_bits);
 filesel.home=make_icon_window(base,DCURXs,2+3*hgt,32,24,1,0,0,home_bits);   
 filesel.start=make_icon_window(base,DCURXs,2+3*hgt+24+3,32,24,1,0,0,start_bits);   
     

 
 
 
 filesel.dir=make_plain_window(base,7*DCURXs,2,width-7*DCURXs-5,DCURYs,0);
 filesel.wild=make_plain_window(base,7*DCURXs,2+hgt,width-7*DCURXs-5,DCURYs,1);
 filesel.ww=make_window(base,2,2+hgt,6*DCURXs+2,DCURYs,0);
 filesel.file=make_plain_window(base,7*DCURXs,2+2*hgt,width-7*DCURXs-5,DCURYs,1);
 filesel.fw=make_window(base,2,2+2*hgt,6*DCURXs+2,DCURYs,0);
 for(i=0;i<nwin;i++){
   filesel.w[i]=make_plain_window(base,6*DCURXs+5,2+(3+i)*hgt,width-6*DCURXs-10,DCURYs,0);
} 

  filesel.ok=make_button(base,width/2-7*DCURXs-3,height-hgt,7*DCURXs,DCURYs,1);
  filesel.cancel=make_button(base,width/2+3,height-hgt,7*DCURXs,DCURYs,1);
  wm_register_close(base,filesel.cancel);
  /*  XSelectInput(display,filesel.wild,BOXEVENT);
      XSelectInput(display,filesel.file,BOXEVENT); */
  filesel.here=1;
  filesel.hot=HOTFILE;
  filesel.pos=strlen(filesel.filetxt);
  filesel.off=0;
}


void stringintersect(target,sother)
char *target,*sother;
{
	int m = strlen(target);
	int n = strlen(sother);
	if (n<m)
	{
		m = n;
	}
	int j=0;
	while (j<m)
	{
		if (target[j] != sother[j])
		{
			break;
		}
		j++;
	}
	target[j] = '\0';
}


int edit_fitem(ch,string,w,off1,pos1,mc)
char ch,*string;
Window w;
int *off1,*pos1,mc;
{
  int l=strlen(string),cp;
  int off=*off1,pos=*pos1,wpos=pos-off;
  /*  plintf(" pos=%d off=%d s=%s \n", 
      pos,off,string); */
  switch(ch){
  case LEFT:
    if(pos>0){
      pos--;
      wpos--;
      if(wpos<0){
	off=off-4;
	if(off<0)off=0;
	wpos=pos-off;
      }
    }
    else
     ping();
    break;
  case RIGHT:
    if(pos<l){
      pos++;
      wpos++;
      if(wpos>mc){
	off=off+4;
	if(off+mc>l)
	  off=l-mc;
	wpos=pos-off;
      }
    }
    else
      ping();
    break;
  case HOME:
    pos=0;
    wpos=0;
    break;
  case END:
    pos=l;
    wpos=mc;
    break;
  case BADKEY:
    return 0;

  case DOWN: fs_scroll(-1);
    return 0;
  case UP:
   fs_scroll(1);
   return 0;
  case PGUP:
   fs_scroll(filesel.nwin);
   return 0;
  case PGDN:
   fs_scroll(-filesel.nwin);
    return 0;    /* junk key  */
  case ESC: 
    return EDIT_ESC;
  case FINE:
    return EDIT_DONE;
  case BKSP:
    /*
    if(pos<l){
      memmov(&string[pos],&string[pos+1],l-pos);
      l--;
    }
    else
     ping();
     break; */
  case DEL:

    if(pos>0){
      memmov(&string[pos-1],&string[pos],l-pos+1);
      pos--;
      wpos--;
      if(wpos<0){
	off=off-4;
	if(off<0)off=0;
	wpos=pos-off;
      }
      l--;
    }
    else
      ping();
    break;
  case TAB:/*TAB completion of file names */
  {
     
     struct dirent *dp;
     /*char ft[100];
     char ftpath[100];
     */
     
     char ft[XPP_MAX_NAME];
     char ftpath[XPP_MAX_NAME];
     
     /*User may have typed ahead (maybe they remember the path they want)"*/
     /*Try to change to that new directory if it is one.*/
     if ((dp=(struct dirent*)opendir(filesel.filetxt))!=NULL)
     {
     	if (strcmp(cur_dir,filesel.filetxt)!=0)
	{
		change_directory(filesel.filetxt);
     		get_directory(cur_dir);
      		redraw_directory();
      		free_finfo(&my_ff); /* delete the old file info */
      		filesel.n0=0; /* back to the top of the list */
      		get_fileinfo(filesel.wildtxt,cur_dir,&my_ff);
      		filesel.n=my_ff.ndirs+my_ff.nfiles;
		strcpy(filesel.filetxt,cur_dir);
		int m = strlen(filesel.filetxt);
		if (filesel.filetxt[m-1] != '/')
		{
			strcat(filesel.filetxt,"/");
		}
      		redraw_fs_text(filesel.filetxt,filesel.file,1);
		redraw_file_list();
		XFlush(display);
	}
	return(EDIT_WAIT); /*Wait for further instruction...*/
     }
      
     int m=strlen(filesel.filetxt)+1;
     //strcpy(ft,filesel.filetxt);
    
     if (m>1)
     {
     	strcpy(ft,filesel.filetxt);
     }
     else /*We are already at the root level of file system!*/
     {
     	strcpy(filesel.filetxt,"/");
    	strcpy(ft,filesel.filetxt);
     }
     
     while ((dp=(struct dirent*)opendir(ft))==NULL)
     {
     	/*This WHILE is perhaps a bit clunky but since we can't be sure of 
	path separator user will type in the box a trial-by-error 
	approach may be more robust.*/
	
        ft[m] = '\0';
     	m--;
	/* A name with no directory part (like the default "model.ode.ps") has no '/'
	   to stop at: m would go below zero and ft[m] would be written before the start
	   of the buffer (a crash).  Stop at the start of the name instead. */
	if (m<0)
	{
		m=0;
		break;
	}
	if ((ft[m] != '/') & (ft[m] != '\\'))
     	{
		ft[m] = '\0';
     		m--;
     	}
	
	if (m<=0)
	{
		if (m<0)m=0;
		break;
	}
     }
     
     
     int n=0;
     ft[0] = '\0'; 
     if (m>  strlen(filesel.filetxt))
     {
     	return(EDIT_WAIT);
     }	
     for (n=0;n<strlen(filesel.filetxt)-m;n++)
     {
        ft[n]=filesel.filetxt[m+n+1];
	ft[n+1] = '\0';
     }
     strcat(ft,"*");
     strcpy(ftpath,filesel.filetxt);
     ftpath[m+1]='\0';
     /*Make sure we are in the correct directory now
     since user could have moved cursor back up _several_ 
     branches in directory tree before hitting tab key.*/
     change_directory(ftpath);
     free_finfo(&my_ff); 
     filesel.n0=0; 
     get_fileinfo_tab(ft,ftpath,&my_ff,filesel.wildtxt);
     filesel.n=my_ff.ndirs+my_ff.nfiles;
     if ((my_ff.ndirs+my_ff.nfiles)==1)
     {
     	if (my_ff.ndirs == 1) /*Only possible directory -- take it.*/
	{
		change_directory(my_ff.dirnames[0]);
      		get_directory(cur_dir);
      		redraw_directory();
      		free_finfo(&my_ff); /* delete the old file info */
      		filesel.n0=0; /* back to the top of the list */
      		get_fileinfo(filesel.wildtxt,cur_dir,&my_ff);
      		filesel.n=my_ff.ndirs+my_ff.nfiles;
		strcpy(filesel.filetxt,cur_dir);
		int m = strlen(filesel.filetxt);
		if (filesel.filetxt[m-1] != '/')
		{
			strcat(filesel.filetxt,"/");
		}
      		redraw_fs_text(filesel.filetxt,filesel.file,1);
	}
	else /*Must be that (my_ff.nfiles == 1) -- but best wait for user to confim they actually want this file by clicking on it.*/ 
	{
		/*Copy the only remaining choice into the file box and wait for user to 
		make final choice.
		*/
		strcpy(filesel.filetxt,cur_dir);
		strcat(filesel.filetxt,"/");
		strcat(filesel.filetxt,my_ff.filenames[0]);
		redraw_fs_text(filesel.filetxt,filesel.file,1);	
	}
     }
     else if (filesel.n > 1) /*Expand the file text to most generic currently represented*/
     {
     		int j=0;
		char U[256];
		if (my_ff.ndirs > 0)
		{
			strcpy(U,my_ff.dirnames[0]);
		}
		else 
		{
			strcpy(U,my_ff.filenames[0]);	
		}
		
		for (j=0;j<filesel.n;j++)
		{
			if (j<my_ff.ndirs)
			{
				stringintersect(U,my_ff.dirnames[j]);
			}
			else
			{
				stringintersect(U,my_ff.filenames[j-my_ff.ndirs]);
			}
			
			if (strlen(U) == 0)/*No common substring*/
			{
				break;
			}
		}
		strcpy(filesel.filetxt,ftpath);
		strcat(filesel.filetxt,U);
		/*Actually don't want to force appending of path separator here
		since we want user to decide between matching directory and files.
		*/
      		redraw_fs_text(filesel.filetxt,filesel.file,1);
     }
     redraw_file_list();
     XFlush(display);
   return 0;
   }
  default:
    if( (ch>=' ') && (ch <= '~')){
      if(strlen(string)>=256)
	ping();
      else {
	movmem(&string[pos+1],&string[pos],l-pos+1);
	string[pos]=ch;
	pos=pos+1;
	wpos++;
	l++;
	if(wpos>mc){
	  off=off+4;
	  if(off+mc>l)
	    off=l-mc;
	  wpos=pos-off;
	}
      }
    }
    break;   
    }
/* all done lets save everything */
  off=pos-wpos;  
  *off1=off;
  *pos1=pos;
 XClearWindow(display,w);
  XDrawString(display,w,small_gc,0,CURY_OFF,string+off,strlen(string)-off);
  cp=DCURXs*(pos-off);
  put_edit_cursor(w,cp);
  return 0;
}    

int selector_key(ev)
XEvent ev;
{
 
 char ch;
 int flag;
 /* plintf(" hot=%d pos=%d \n",filesel.hot,filesel.pos); */
 ch=get_key_press(&ev);
 switch(filesel.hot){
 case HOTFILE:
   flag=edit_fitem(ch,filesel.filetxt,filesel.file,
		   &(filesel.off),&(filesel.pos),29);
   if(flag==EDIT_DONE)return 1;
   if(flag==EDIT_ESC) return 2; 
   return(0);
 case HOTWILD:
   flag=edit_fitem(ch,filesel.wildtxt,filesel.wild,
		   &(filesel.off),&(filesel.pos),29);
   if(flag==EDIT_DONE){
     new_wild();
     return 0;
   }
   if(flag==EDIT_ESC)return 2;
   return 0;
 }
 return 0;
}

   

 
void destroy_selector()
{
 filesel.here=0;
 waitasec(ClickTime);
 XDestroySubwindows(display,filesel.base);
 XDestroyWindow(display,filesel.base);
 free_finfo(&my_ff);
}

 
int file_selector_x(char *title,char *file,char *wild);
/* the file chooser; the real work is in file_selector_x() */
int file_selector(title,file,wild)
 char *title;
 char *wild,*file;
{
  int h,r;
  char *init=strdup(file);
  h=rec_text_begin(init);
  r=file_selector_x(title,file,wild);
  rec_text_end(h,r,title,file);
  free(init);
  return(r);
}

int file_selector_x(title,file,wild)
 char *title;
 char *wild,*file;
{
  int i,sr;
  /* scripted answer ("ans filename", "ok" or "cancel") */
  sr=script_take_text(title,file,200);
  if(sr==1)return 1;
  if(sr==-1)return 0;
  if(!get_directory(cur_dir))
 return 0;
 if(!get_fileinfo(wild,cur_dir,&my_ff))
  return 0;
  
 create_file_selector(title,file,wild);
 i=do_file_select_events();
 destroy_selector();
 XFlush(display);/*Need to do this otherwise the file dialog hangs around*/
 if(i==0)return 0;
 /* plintf(" Got a file: %s \n",filesel.filetxt); */
 strcpy(file,filesel.filetxt);
 return 1; /* got a file name */

}

void reset_sliders()
{
  int i;
  double val;
  PAR_SLIDER *p;
  for(i=0;i<MAX_PAR_SLIDERS;i++){
    p=&my_par_slide[i];
    if(p->use){
      if(p->type==ICBOX)
	val=last_ic[p->index];
      else
	get_val(p->parname,&val);
      p->val=val;
      set_slide_pos(p);
      expose_slider(p->slide,p);
      expose_slider(p->top,p);
    }
  }
}
    
void redraw_slide(p)
     PAR_SLIDER *p;
{
  expose_slider(p->slide,p);
  expose_slider(p->top,p);
  expose_slider(p->left,p);
  expose_slider(p->right,p);
}

void set_slide_pos(p)
     PAR_SLIDER *p;
{
  double pos;
  int ip;
  pos=2. + (p->l-4)*(p->val-p->lo)/(p->hi-p->lo);
  ip=(int)pos;
  if(ip<2)ip=2;
  if(ip>(p->l-2))ip=p->l-2;
  p->pos=ip;
}

void slide_release(w)
     Window w;
{
  int i;
  for(i=0;i<MAX_PAR_SLIDERS;i++)
    do_slide_release(w,&my_par_slide[i]);
}

void do_slide_release(w,p)
     Window w;
     PAR_SLIDER *p;
{
  if(p->use==0)return;
  if(p->slide==w){
    {double zold=p->val;
     if(p->type==ICBOX)zold=last_ic[p->index];else get_val(p->parname,&zold);
     rec_set(p->parname,zold,p->val);}
    set_val(p->parname,p->val);
    if(p->type==ICBOX)
      last_ic[p->index]=p->val;
    redraw_ics();
    redraw_params();
  }
}

void slider_motion(ev)
     XEvent ev;
{
  int x,i;
  Window w;
  w=ev.xmotion.window;
  x=ev.xmotion.x;
  /* printf(" state=%d\n",ev.xmotion.state); */
  for(i=0;i<MAX_PAR_SLIDERS;i++)
    do_slide_motion(w,x,&my_par_slide[i],ev.xmotion.state);
}


void do_slide_motion(w,x,p,s)
     PAR_SLIDER *p;
     Window w;
     int x,s;
{
  if(w==p->slide){
    p->pos=x;
    if(x<2)
      p->pos=2;
    if(x>(p->l-2))
      p->pos=p->l-2;
    expose_slider(p->slide,p);
    if(p->use){
      p->val=p->lo+ (p->hi-p->lo)*(double)(p->pos-2)/(double)(p->l-4);
      expose_slider(p->top,p);
      set_val(p->parname,p->val);
        if(p->type==ICBOX)
      last_ic[p->index]=p->val;
	if(s<300)
	  slide_update_plot(SLIDEEQ&&p->type==PARAMBOX&&slide_eq_available());
    }
  }
}
 
    

void enter_slides(w,val)
     Window w;
     int val;
{
  int i;
  if(w==slide_plus||w==slide_minus||w==slide_eqw||w==slide_trw||
     w==slide_allw||w==slide_sepw||w==slide_strw||w==slide_sunw)
    XSetWindowBorderWidth(display,w,val+1);
  for(i=0;i<MAX_PAR_SLIDERS;i++)
    enter_slider(w,&my_par_slide[i],val);
}


void enter_slider(w,p,val)
     Window w;
     int val;
     PAR_SLIDER *p;
{
  if(w==p->top||w==p->go)
      XSetWindowBorderWidth(display,w,val+1);
}


void expose_slides(w)
     Window w;
{
  int i;
  if(w==slide_eqw){draw_slide_toggle(w,"eq",SLIDEEQ&&slide_eq_available());return;}
  if(w==slide_trw){draw_slide_toggle(w,"tr",SLIDETRAJ);return;}
  if(w==slide_allw){draw_slide_toggle(w,"all",SLIDEALL&&slide_all_available());return;}
  if(w==slide_sepw){draw_slide_toggle(w,"sep",SLIDESEP);return;}
  if(w==slide_strw){draw_slide_toggle(w,"str",SLIDESTR&&slide_all_available());return;}
  if(w==slide_sunw){draw_slide_toggle(w,"sun",SLIDESUN&&slide_all_available());return;}
  if(w==slide_plus||w==slide_minus){
    int cx=DCURXs+2,cy=(DCURYs+2)/2,r=DCURXs/2+1;
    XDrawLine(display,w,small_gc,cx-r,cy,cx+r,cy);
    if(w==slide_plus)
      XDrawLine(display,w,small_gc,cx,cy-r,cx,cy+r);
    return;
  }
  for(i=0;i<MAX_PAR_SLIDERS;i++)
    expose_slider(w,&my_par_slide[i]);
}


void expose_slider(w,p)
     PAR_SLIDER *p;
     Window w;
{
  
  int x,len=12*DCURXs;
  char top[256];
  if(w==p->slide){draw_slider(w,p->pos,p->hgt,p->l);return;}
  if(w==p->go){
      XDrawString(display,w,small_gc,2,0.75*CURY_OFFs,"go",2);
      return;
    }
  if(p->use){
    
    if(w==p->left){
      sprintf(top,"%.16g",p->lo);
      x=1;
      XClearWindow(display,w);
      XDrawString(display,w,small_gc,x,CURY_OFFs,top,strlen(top));
      return;
    }
    if(w==p->right){
      sprintf(top,"%.16g",p->hi);
      x=1;
      if(strlen(top)<12)
	x=len-DCURXs*strlen(top)-1;
      XClearWindow(display,w);
      XDrawString(display,w,small_gc,x,CURY_OFFs,top,strlen(top));
      return;
    }
    if(w==p->top){
      sprintf(top,"%s=%.16g",p->parname,p->val);
      XClearWindow(display,w);
      XDrawString(display,w,small_gc,2,CURY_OFFs,top,strlen(top));
    }
  }
  else {
    if(w==p->top){
      sprintf(top,"Par/Var?");
      x=1;
      XClearWindow(display,w);
      XDrawString(display,w,small_gc,x,CURY_OFFs,top,strlen(top));
    }
  }
    
}
 

void draw_slider(w,x,hgt,l)
     int x,hgt,l;
     Window w;
{
  int x0=x-2,i;
  if(x0<0)x0=0;
  if(x0>(l-4))x0=l-4;
  XClearWindow(display,w);
  for(i=0;i<4;i++)
    XDrawLine(display,w,small_gc,x0+i,0,x0+i,hgt);
}
     

void make_par_slider(base,x,y,width,index)
     Window base;
     int x,y,width,index;
{

  int mainhgt=3*(DCURYs+2);
  int mainwid=32*DCURXs;
  int xs;
  int type,idx;
  double val,lo,hi;
  char canon[20];
  Window w;
  PAR_SLIDER *p=&my_par_slide[index];
  if(mainwid<(width+4))mainwid=width+4;

  /* unmapped: place_slide_windows() shows the rows that are in use */
  w=make_plain_unmapped_window(base,x,y,mainwid,mainhgt,1);
  p->main=w;
  xs=(mainwid-width-4)/2;
  p->slide=make_window(w,xs,DCURYs+5,width+4,DCURYs-4,1);
  p->go=make_window(w,xs+width+8,DCURYs+5,3*DCURXs,DCURYs-3,1);
  p->top=make_window(w,2,2,mainwid-6,DCURYs,1);
  p->left=make_window(w,2,2*DCURYs+3,12*DCURXs,DCURYs,0);
  p->right=make_window(w,mainwid-12*DCURXs-4,2*DCURYs+3,
					12*DCURXs,DCURYs,0);
  p->lo=0.0;
  p->hi=1.0;
  p->val=0.5;
  p->use=0;
  p->type=PARAMBOX;
  p->index=0;
  p->l=width+4;
  p->pos=(width+4)/2;
  p->parname[0]=0;
  p->hgt=DCURYs-4;

  /* set from  @ S<n>=name, SLO<n>=low, SHI<n>=high  */
  if(notAlreadySet.SLIDERN[index]==0){
    if(slide_lookup(SLIDERVAR[index],&type,&idx,&val,canon)){
      strcpy(p->parname,canon);
      p->type=type;
      p->index=idx;
      p->val=val;
      slide_default_range(val,&lo,&hi);
      if(notAlreadySet.SLIDERNLO[index]==0)lo=SLIDERLO[index];
      if(notAlreadySet.SLIDERNHI[index]==0)hi=SLIDERHI[index];
      if(hi<=lo)slide_default_range(val,&lo,&hi);
      p->lo=lo;
      p->hi=hi;
      p->use=1;
      set_slide_pos(p);
    }
    else
      plintf("Slider %d: %s is not a parameter or variable\n",index+1,
	     SLIDERVAR[index]);
  }
}

 

/*     The rest of the code is good     
                    |
                    V
  */

void make_new_ic_box()
{
  if(ICBox.xuse){
    XRaiseWindow(display,ICBox.base);
    return;
  }
  make_box_list_window(&ICBox,ICBOX);
  make_icon((char*)ic_bits,ic_width,ic_height,ICBox.base);
  
}


void make_new_bc_box()
{
    if(BCBox.xuse){
      XRaiseWindow(display,BCBox.base);
      return;
    }
  make_box_list_window(&BCBox,BCBOX);
  make_icon((char*)bc_bits,bc_width,bc_height,BCBox.base);
}

void make_new_delay_box()
{ 
  if(DelayBox.use==0)return;
 if( DelayBox.xuse==1){
       XRaiseWindow(display,DelayBox.base);
   return;
 }
  make_box_list_window(&DelayBox,DELAYBOX);
  make_icon((char*)delay_bits,delay_width,delay_height,DelayBox.base);
}

void make_new_param_box()
{
  if(ParamBox.use==0)return;
  if(ParamBox.xuse==1){
        XRaiseWindow(display,ParamBox.base);
    return;
  }
  make_box_list_window(&ParamBox,PARAMBOX);
  make_icon((char*)param_bits,param_width,param_height,ParamBox.base);
}

void initialize_box()
{
 
  make_box_list(&ICBox,"Initial Data","ICs",NODE+NMarkov,ICBOX,1);
  if(NUPAR>0) make_box_list(&ParamBox,"Parameters","Par",NUPAR,PARAMBOX,1);
  else ParamBox.use=0;
  if(NDELAYS>0)
    make_box_list(&DelayBox,"Delay ICs","Delay", NODE,DELAYBOX,1);
  else 
    DelayBox.use=0;
  make_box_list(&BCBox,"Boundary Conds","BCs",NODE,BCBOX,1);
  

 /*  Iconify them !!   */
 /*  if(noicon==0){
 if(ICBox.xuse)XIconifyWindow(display,ICBox.base,screen);
 if(DelayBox.xuse) XIconifyWindow(display,DelayBox.base,screen);
 if(ParamBox.xuse) XIconifyWindow(display,ParamBox.base,screen);
  if(BCBox.xuse)XIconifyWindow(display,BCBox.base,screen);
  } */ 
}


/* One row of a parameter/IC/BC/delay box: name, editable value, and (ICs
   only) the little mark window. */
static void make_box_row(BoxList *b,int i)
{
  int wid1=16*DCURXs,wid2=22*DCURXs,hgt=DCURYs+4;
  int x=DCURXs;
  int y=DCURYs+(hgt+4)*i+1.5*hgt;
  b->w[i]=make_plain_window(b->base,x,y,wid1,hgt,0);
  b->we[i]=make_plain_window(b->base,x+wid1+2,y,wid2,hgt,1);
  XSelectInput(display,b->w[i],BOXEVENT);
  if(b->type==ICBOX)
    b->ck[i]=make_plain_window(b->base,1,y,6,DCURYs,1);
}

/* height of a box window that shows nrow rows (see make_box_list_window) */
static int box_height_for_rows(int nrow)
{
  int hgt=DCURYs+4;
  return (nrow+4)*(hgt+4)+2*hgt;
}

/* The window manager lets the person drag the box to any height between the
   limits we gave it.  Change the number of rows IN PLACE: the window the
   person is dragging stays the same window, so the drag keeps working. */
static void resize_box_rows(BoxList *b,int nrow)
{
  int i,hgt=DCURYs+4,y,old=b->nwin,oldn0=b->n0;
  if(nrow==old)return;
  if(nrow<old){
    for(i=nrow;i<old;i++){
      XDestroyWindow(display,b->w[i]);
      XDestroyWindow(display,b->we[i]);
      if(b->type==ICBOX)XDestroyWindow(display,b->ck[i]);
    }
  }
  else {
    for(i=old;i<nrow;i++)
      make_box_row(b,i);
  }
  b->nwin=nrow;
  if(b->n0+b->nwin>b->n)b->n0=b->n-b->nwin;
  if(b->n0<0)b->n0=0;
  if(HotBox==b&&(HotBoxItem>=nrow||b->n0!=oldn0))
    HotBoxItem=-1;
  if(b->type==ICBOX){
    y=DCURYs+(hgt+4)*nrow+1.5*hgt;
    XMoveWindow(display,b->xvt,(b->minwid-24)/3,y);
    XMoveWindow(display,b->pp,(b->minwid-24)/3+6*DCURXs,y);
    XMoveWindow(display,b->arr,(b->minwid-24)/3+12*DCURXs,y);
  }
  XFlush(display);
  /* the old windows that are still there show different items if the list
     slid; the new ones get expose events of their own */
  for(i=b->n0;i<b->n0+old&&i<b->n0+nrow;i++)
    draw_one_box(*b,i);
  if(b->type==ICBOX){
    for(i=0;i<b->nwin;i++){
      if(b->isck[i+b->n0])
	XDrawString(display,b->ck[i],small_gc,0,CURY_OFFs,"*",1);
      else
	XClearWindow(display,b->ck[i]);
    }
  }
}

void resize_par_box(win)
Window win;
{
  unsigned int h,w;
  int nwin;
  BoxList *b=NULL;

  if(ICBox.xuse==1&&win==ICBox.base)b=&ICBox;
  else if(ParamBox.xuse==1&&win==ParamBox.base)b=&ParamBox;
  else if(BCBox.xuse==1&&win==BCBox.base)b=&BCBox;
  else if(DelayBox.xuse==1&&win==DelayBox.base)b=&DelayBox;
  if(b==NULL)return;

  get_new_size(win,&w,&h);
  get_nrow_from_hgt(h,&nwin,(int*)&w);
  if(nwin>b->n)nwin=b->n;
  if(nwin<1)nwin=1;
  resize_box_rows(b,nwin);
}
 
/* this returns the fixed width, the number of entries
    allowed 
*/

void get_nrow_from_hgt(h,n,w)
     int h;
     int *n;
     int *w;
{
 int hgt=DCURYs+4;
 *w=28*DCURXs;
 /* inverse of  h=(n+4)*(hgt+4)+2*hgt  */
  *n= (h-2*hgt)/(hgt+4)-4;
}

void destroy_box(BoxList *b)
{

  /*int n,nrow;
  */
  if(b->xuse==0)return;
  b->xuse=0;
  XFlush(display);
  XSetInputFocus(display,main_win,RevertToParent,CurrentTime);
  if(b->use==0)return;
  waitasec(ClickTime);


  XDestroySubwindows(display,b->base);
  XDestroyWindow(display,b->base);

  /*n=b->n;
  nrow=b->nwin;
  */
  /* now free up stuff */
  free(b->w);
  free(b->we);
  if(b->type==ICBOX){
    free(b->ck);
    free(b->isck);
  }
  waitasec(200);
  XFlush(display);


  
}


void make_box_list_window(BoxList *b,int type)
{
int nrow,n;
 int x,y;
 int xb1,xb2,xb3,xb4;
 int i,wid1,wid2;
 int width,height,wid,hgt,minrows;
 
 
 
 Window base;
  XTextProperty winname,iconame;
   XSizeHints size_hints;
   n=b->n;
   nrow=b->nwin;
 



 wid1=16*DCURXs;
 wid2=22*DCURXs;
 wid=wid1+wid2+DCURXs;
 hgt=DCURYs+4;
 height=box_height_for_rows(nrow);
 width=wid+8*DCURXs;
 b->minwid=width;
 minrows=(n<3)?n:3;
 b->minhgt=box_height_for_rows(minrows);
 base=make_plain_window(RootWindow(display,screen),0,0,width,height,4);
 b->base=base;
 XStringListToTextProperty(&b->wname,1,&winname);
 XStringListToTextProperty(&b->iname,1,&iconame);
 size_hints.flags=PPosition|PSize|PMinSize|PMaxSize;
 size_hints.x=0;
 size_hints.y=0;
 size_hints.width=width;
 size_hints.height=height;
 size_hints.min_width=width;
 size_hints.min_height=b->minhgt;
 size_hints.max_width=width; 
 size_hints.max_height=box_height_for_rows(n); 
 XClassHint class_hints;
 class_hints.res_name="";
 class_hints.res_class="";
 XSetWMProperties(display,base,&winname,&iconame,NULL,0,&size_hints,NULL,&class_hints);
 /* room for every row: the person can drag the window taller */
 b->w = (Window *)malloc(n*sizeof(Window));
 b->we = (Window *)malloc(n*sizeof(Window));
 if(type==ICBOX){
   b->ck=(Window *)malloc(n*sizeof(Window));
   b->isck=(int *)malloc(n*sizeof(int));
   for(i=0;i<n;i++)
     b->isck[i]=0;
}
 /*
 xb1=(width-19*DCURXs)/2;
 */
 xb1 = 2+7*DCURXs+14;
 /*
 xb2=xb1+4*DCURXs;
 xb3=xb2+9*DCURXs;
 xb4=xb3+8*DCURXs;
 */
 xb2=xb1+7*DCURXs+14;
 xb3=xb2+7*DCURXs+14;
 xb4=xb3+7*DCURXs+14;
 /*
 b->close=make_button(base,2,5,5*DCURXs,DCURYs,1);
 b->ok=make_button(base,xb1,5,2*DCURXs,DCURYs,1);
 b->def=make_button(base,xb2,5,7*DCURXs,DCURYs,1);
 b->cancel=make_button(base,xb3,5,6*DCURXs,DCURYs,1);
  b->go=make_button(base,xb4,5,2*DCURXs,DCURYs,1);
  */
  b->close=make_button(base,2,5,7*DCURXs+10,DCURYs,1);
 wm_register_close(base,b->close);
 b->ok=make_button(base,xb1,5,7*DCURXs+10,DCURYs,1);
 b->def=make_button(base,xb2,5,7*DCURXs+10,DCURYs,1);
 b->cancel=make_button(base,xb3,5,7*DCURXs+10,DCURYs,1);
  b->go=make_button(base,xb4,5,7*DCURXs+10,DCURYs,1);
  xb1=DCURXs+wid1+wid2+12;
  /*
  b->up=make_button(base,xb1,2*DCURYs,3*DCURXs,DCURYs,1);
  b->dn=make_button(base,xb1,2*DCURYs+DCURYs+4,3*DCURXs,DCURYs,1);
  b->pgup=make_button(base,xb1,2*DCURYs+2*DCURYs+8,3*DCURXs,DCURYs,1);
  b->pgdn=make_button(base,xb1,2*DCURYs+3*DCURYs+12,3*DCURXs,DCURYs,1);
*/

  b->up=make_icon_window(base,xb1,1.75*DCURYs+24+3,32,24,1,0,0,lineup_bits);
  b->dn=make_icon_window(base,xb1,1.75*DCURYs+48+6,32,24,1,0,0,linedn_bits);
  b->pgup=make_icon_window(base,xb1,1.75*DCURYs,32,24,1,0,0,pageup_bits);
  b->pgdn=make_icon_window(base,xb1,1.75*DCURYs+72+9,32,24,1,0,0,pagedn_bits);

 for(i=0;i<nrow;i++)
   make_box_row(b,i);

 y=DCURYs+(hgt+4)*nrow+1.5*hgt;
 x=(width-24)/3;
if(type==ICBOX){
 b->xvt=make_window(base,x,y,5*DCURXs,DCURYs,1);
  b->pp=make_window(base,x+6*DCURXs,y,5*DCURXs,DCURYs,1);
  b->arr=make_window(base,x+12*DCURXs,y,5*DCURXs,DCURYs,1);
}
 
 b->xuse=1;
}


void make_box_list(b,wname,iname,n,type,use)
BoxList *b;
char *wname,*iname;
int n,type,use;
{
 int nrow,i;
 char sss[256];
 double z;

   nrow=10;

if(n<10)nrow=n;
 b->xuse=0;
 b->use=use;
 b->mc=21;
 b->type=type;
 b->n=n;
 b->n0=0;
 b->nwin=nrow;
 b->value=(char **)malloc(n*sizeof(char*));
 b->pos=(int *)malloc(n*sizeof(int));
 b->off=(int *)malloc(n*sizeof(int));
 b->iname=(char *)malloc(strlen(iname)+5);
 strcpy(b->iname,iname);
 b->wname=(char *)malloc(strlen(wname)+5);
 strcpy(b->wname,wname);

   
 for(i=0;i<n;i++){
   b->value[i]=(char *)malloc(256);
   switch(type){
   case PARAMBOX:
    get_val(upar_names[i],&z);
    sprintf(sss,"%.16g",z);
    set_edit_params(b,i,sss);
    break;
   case ICBOX:
     sprintf(sss,"%.16g",last_ic[i]);
     set_edit_params(b,i,sss); 
     break;
   case BCBOX:
     set_edit_params(b,i,my_bc[i].string);
     break;
   case DELAYBOX:
     set_edit_params(b,i,delay_string[i]);
     break;
   }
 }
}

 

 
 
 /* this is added to take care of making sure
     exposure of the boxes is easily taken care of
  */


void do_box_expose(w)
Window w;
{
 

 if(ICBox.xuse)display_box(ICBox,w);
 if(BCBox.xuse)display_box(BCBox,w);
 if(ParamBox.xuse)display_box(ParamBox,w);
 if(DelayBox.xuse)display_box(DelayBox,w);
 }

 



void justify_string(w1,s1)
     Window w1;
     char *s1;
{
  int n1=strlen(s1)*DCURXs,nt=10*DCURXs;
  int i=0;
  if(n1<nt)
    i=nt-n1;
  XClearWindow(display,w1);
  XDrawString(display,w1,small_gc,i,CURY_OFFs,s1,strlen(s1));
}

/* new code is a bit tricky here - we dont want 
   to draw it if it is not visible 
    there are nwin windows covering indexes 
    n0,n0+1,...n0+nwin-1 
    if the index is beyond this dont draw it
*/
 

void draw_one_box(b,index)
int index;
BoxList b;
{
 Window w,we;

 
 int n0=b.n0;
 int n1=n0+b.nwin-1;
 int i;
 if(b.xuse==0)return; 
 if(index<n0||index>n1)return; /* don't draw the ones out of range*/
 i=index-n0;
 w=b.w[i];
 we=b.we[i];
 switch(b.type){
	case PARAMBOX:
	  	draw_editable(we,b.value[index],
		b.off[index],b.pos[index],b.mc);
		justify_string(w,upar_names[index]);
		break;
         case BCBOX:
                justify_string(w,my_bc[index].name);
		draw_editable(we,b.value[index],b.off[index],
		b.pos[index],b.mc);
		break;
	case ICBOX:
	        draw_editable(we,b.value[index],b.off[index],
		b.pos[index],b.mc);
                justify_string(w,uvar_names[index]);
		break;
	case DELAYBOX:
                justify_string(w,uvar_names[index]);
		draw_editable(we,b.value[index],b.off[index],
		b.pos[index],b.mc);
		break;
		}
  }



void redraw_params()
{
 int i;
 double z;
 evaluate_derived();
 if(ParamBox.use) for(i=0;i<NUPAR;i++){
   get_val(upar_names[i],&z);
   add_edit_float(&ParamBox,i,z);
   draw_one_box(ParamBox,i);
 }
 reset_sliders();
}


void redraw_delays()
{
 int i;
 if(DelayBox.use)for(i=0;i<NODE;i++)draw_one_box(DelayBox,i);
}

void redraw_ics()
{
 int i,in;
 for(i=0;i<NODE+NMarkov;i++){
   add_edit_float(&ICBox,i,last_ic[i]);
   draw_one_box(ICBox,i);
 }
  reset_sliders();
 if(ICBox.xuse==0)return;
 for(i=0;i<ICBox.nwin;i++){
   in=i+ICBox.n0;
   if(ICBox.isck[in])
     XDrawString(display,ICBox.ck[i],small_gc,0,CURY_OFFs,"*",1);
   else
     XClearWindow(display,ICBox.ck[i]);
 }

}

void redraw_bcs()
{
 int i;
 for(i=0;i<NODE;i++)draw_one_box(BCBox,i);
}

void display_box(b,w)
BoxList b;
Window w;
{
 int i;
 int n0=b.n0;
 int n1=n0+b.nwin;
 int index;
 if(b.xuse==0)return;
 if(b.close==w)XDrawString(display,w,small_gc,5,CURY_OFFs,
	"Close",5);
 if(b.go==w)XDrawString(display,w,small_gc,5,CURY_OFFs,
	"Go",2);
 if(b.ok==w)XDrawString(display,w,small_gc,5,CURY_OFFs,
	"OK",2);
 if(b.cancel==w)XDrawString(display,w,small_gc,5,CURY_OFFs,
	"Cancel",6);
if(b.def==w)XDrawString(display,w,small_gc,5,CURY_OFFs,
	"Default",7);
if(b.up==w)
{
	/*XDrawString(display,w,small_gc,5+DCURX,CURY_OFFs,
	"^",1);
	*/
}
 if(b.dn==w)
 {
  	/*XDrawString(display,w,small_gc,5+DCURX,CURY_OFFs,
	"v",1);*/
}
 if(b.pgup==w)
 {
 	/*XDrawString(display,w,small_gc,5,CURY_OFFs,
        "^^",2);*/
}
if(b.pgdn==w)
{
	/*XDrawString(display,w,small_gc,5,CURY_OFFs,
	"vv",2);*/
}
 if(b.type==ICBOX){
   if(b.xvt==w)
     XDrawString(display,w,small_gc,3,CURY_OFFs,"xvst",4);
   if(b.pp==w)
     XDrawString(display,w,small_gc,3,CURY_OFFs,"xvsy",4);
   if(b.arr==w)
     XDrawString(display,w,small_gc,3,CURY_OFFs,"arry",4);
 }
 
 for(i=0;i<b.nwin;i++)
 if(b.w[i]==w||b.we[i]==w){
		draw_one_box(b,i+b.n0);
		return;
   }
 if(b.type==ICBOX){
   for(i=0;i<b.nwin;i++){
     index=i+b.n0;
     if(index>=n0&&index<n1){
       if(b.ck[i]==w&&b.isck[index]==1)
	 XDrawString(display,w,small_gc,5,CURY_OFFs,"*",1);
     }
   }
 } 
}


void box_enter_events(w,yn)
     Window w;
     int yn;
{
 int i;
 int val;
 if(yn==1)
   val=2;
 else 
   val=1;
if(ICBox.xuse)box_enter(ICBox,w,val);
 if(BCBox.xuse)box_enter(BCBox,w,val);
 if(ParamBox.xuse)box_enter(ParamBox,w,val);
 if(DelayBox.xuse)box_enter(DelayBox,w,val);
 if(ICBox.xuse&&(w==ICBox.xvt||w==ICBox.pp||w==ICBox.arr))
   XSetWindowBorderWidth(display,w,val);
 /* the names in the Par and IC windows are clickable: outline on hover */
 if(ParamBox.xuse)
   for(i=0;i<ParamBox.nwin;i++)
     if(w==ParamBox.w[i])XSetWindowBorderWidth(display,w,(val==2)?1:0);
 if(ICBox.xuse)
   for(i=0;i<ICBox.nwin;i++)
     if(w==ICBox.w[i])XSetWindowBorderWidth(display,w,(val==2)?1:0);
 if(ICBox.xuse==0)return;
 for(i=0;i<ICBox.nwin;i++)
   if(w==ICBox.ck[i])
    XSetWindowBorderWidth(display,w,val);

}


void box_enter(b,w,val)
     BoxList b;
     Window w;
     int val;
{
       if(w==b.ok||w==b.cancel||w==b.def||w==b.go||w==b.close||
	  w==b.dn||w==b.up||w==b.pgdn||w==b.pgup)
	 XSetWindowBorderWidth(display,w,val);

}


int find_the_box(b,w,index)
BoxList b;
Window w;
int *index;
{
 int i;
 if(b.xuse==0)return(0);
 for(i=0;i<b.nwin;i++)
 if(w==b.we[i]){
		*index=i+b.n0;
		return(1);
 }
 *index=-1;
 return(0);
}
 


void set_up_xvt()
{
  int i;
  int plot_list[10];
  int n=0;
  for(i=0;i<ICBox.n;i++)
    if(ICBox.isck[i]){
      if(n<10){
	plot_list[n]=i+1;
	n++;
      }
      ICBox.isck[i]=0;
    }
  for(i=0;i<ICBox.nwin;i++)
    XClearWindow(display,ICBox.ck[i]);
  if(n>0)
    graph_all(plot_list,n,0);
}


void set_up_pp()
{
int i;
int plot_list[3],n=0;
 
 for(i=0;i<ICBox.n;i++)
    if(ICBox.isck[i]){
      if(n<3){
	plot_list[n]=i+1;
	n++;
      }
      ICBox.isck[i]=0;
    }
 for(i=0;i<ICBox.nwin;i++)
   XClearWindow(display,ICBox.ck[i]);
 if(n>1)
   graph_all(plot_list,n,1);
}


void set_up_arry()
{
int i;
int plot_list[2],n=0;
 
 for(i=0;i<ICBox.n;i++)
    if(ICBox.isck[i]){
      if(n<2){
	plot_list[n]=i+1;
	n++;
      }
      ICBox.isck[i]=0;
    }
 for(i=0;i<ICBox.nwin;i++)
   XClearWindow(display,ICBox.ck[i]);
 if(n==2)
  optimize_aplot(plot_list);
}


void redraw_entire_box(b)
     BoxList *b;
{
  if(b->xuse==0)return;
  switch(b->type){
  case PARAMBOX:
    redraw_params();
    return;
  case BCBOX:
    redraw_bcs();
    return;
  case ICBOX:
    redraw_ics();
    return;
  case DELAYBOX:
    redraw_delays();
    return;
  }
}


void do_box_button(b,w)
     BoxList *b;
     Window w;
{
 int i,n=b->nwin;
 if(b->xuse==0)return;
 if(w==b->close)
   {destroy_box(b);
     return;
   }
 if(w==b->ok||w==b->go)
   load_entire_box(b);
 if(w==b->cancel)
   redraw_entire_box(b);
 if(w==b->go){rec_go();run_now();}
 if(w==b->def&&b->type==PARAMBOX)
   set_default_params();
 if(w==b->def&&b->type==ICBOX)
   set_default_ics();
  
 /* now for the "scrolling"

  */
  if(w==b->up)box_list_scroll(b,1);
  if(w==b->pgup)box_list_scroll(b,b->nwin);
  if(w==b->dn)box_list_scroll(b,-1);
  if(w==b->pgdn)box_list_scroll(b,-b->nwin);

 for(i=0;i<n;i++){
   if(w==b->we[i]){
     XSetInputFocus(display,w,RevertToParent,CurrentTime);
     check_box_cursor();
     HotBoxItem=i;
     HotBox=b;
     draw_editable(w,b->value[i+b->n0],b->off[i+b->n0],b->pos[i+b->n0],b->mc);
   }
 }
    
 if(b->type==PARAMBOX||b->type==ICBOX){
   for(i=0;i<b->nwin;i++)
     if(w==b->w[i]){
       attach_slider(b->type,i+b->n0);
       break;
     }
 }
    
 if(b->type==ICBOX){
   for(i=0;i<b->nwin;i++){
     if(w==b->ck[i]){
       b->isck[i+b->n0]=1-b->isck[i+b->n0];
       if(b->isck[i+b->n0])
	 XDrawString(display,w,small_gc,0,CURY_OFFs,"*",1);
       else
	 XClearWindow(display,w);
     }
   }
   if(w==b->xvt){
     set_up_xvt();
   }
   if(w==b->pp){
     set_up_pp();
   }
  
   if(w==b->arr){
     set_up_arry();
   }
 }
}
   



void box_list_scroll(b,i)
     BoxList *b;
     int i;
{
 int n0=b->n0;
 int new;
 int nw=b->nwin,n=b->n;
 int nend;
 if(n<=nw)return;  /* do nothing - there is nothing to do */
 new=n0-i;
 nend=new+nw;
 if(new<0)new=0;
 if(nend>n)new=n-nw;
 b->n0=new;
  switch(b->type){
 case PARAMBOX:
  load_entire_box(b); 
  redraw_params();
  reset_sliders();
   break;
 case BCBOX:
  load_entire_box(b);
   redraw_bcs();

   break;
 case ICBOX:
   load_entire_box(b);
   redraw_ics();
  reset_sliders();
   break;
 case DELAYBOX:
   load_entire_box(b);
   redraw_delays();
   break;
 }
}



void box_buttons(w)
Window w;
{
  
  if(ICBox.xuse)do_box_button(&ICBox,w);
  if(BCBox.xuse)do_box_button(&BCBox,w);
  if(DelayBox.xuse)do_box_button(&DelayBox,w);
  if(ParamBox.xuse)do_box_button(&ParamBox,w);

}


void box_keypress(ev,used)
     XEvent ev;
     int *used;
{


  if(ICBox.xuse){do_box_key(&ICBox,ev,used);if(*used)return;}
  if(BCBox.xuse){do_box_key(&BCBox,ev,used);if(*used)return;}
  if(DelayBox.xuse){do_box_key(&DelayBox,ev,used);if(*used)return;}
  if(ParamBox.xuse){do_box_key(&ParamBox,ev,used);if(*used)return;}

}


void do_box_key(b,ev,used)
     int *used;
     BoxList *b;
     XEvent ev;
{
  Window w=ev.xkey.window;
  char ch;
  Window focus;
  int rev,n=b->nwin,i,j,flag;
  *used=0;
  if(b->xuse==0)return;
  for(i=0;i<n;i++){
    if(b->we[i]==w){
        XGetInputFocus(display,&focus,&rev);
        if(w==focus){
	  *used=1;
	  ch=get_key_press_nr(&ev);     /* typing: the committed value is recorded instead */
	  flag=edit_bitem(b,i,ch);
	  if(flag==EDIT_NEXT&&n>1){
	    j=i+1;
	    if(j==n)j=0;
	    XSetInputFocus(display,b->we[j],RevertToParent,CurrentTime);
	    set_value_from_box(b,i);
              
	    HotBoxItem=j;
            draw_editable(b->we[i],b->value[i+b->n0],
			  b->off[i+b->n0],b->pos[i+b->n0],b->mc);
	    draw_editable(b->we[j],b->value[j+b->n0],
			  b->off[j+b->n0],b->pos[j+b->n0],b->mc);
	    if(b->type==PARAMBOX||b->type==ICBOX)reset_sliders();
	  }
	    
          if(flag==EDIT_DONE){
	    HotBoxItem=-1;
	    XSetInputFocus(display,main_win,RevertToParent,CurrentTime);
	    load_entire_box(b);
	  }
	  if(flag==EDIT_ESC){
	    HotBoxItem=-1;
	    XSetInputFocus(display,main_win,RevertToParent,CurrentTime);
	  }
	}
    }
  }
}
	  



void man_ic()
{
  int done,index=0;
  double z;
  char name[256],junk[256];
  while(1){
    sprintf(name,"%s :",uvar_names[index]);
    z=last_ic[index];
    done=new_float(name,&z);
    if(done==0){
      last_ic[index]=z;
      sprintf(junk,"%.16g",z);
      set_edit_params(&ICBox,index,junk);
      draw_one_box(ICBox,index);
      index++;
      if(index>=NODE+NMarkov)return;
    }
    if(done==-1)return;
  }
}

void new_parameter()
{
  int done,index;
  double z;
  char name[256],value[256],junk[256];
  while(1){
    name[0]=0;
    done=new_string("Parameter:",name);
    if(strlen(name)==0||done==0){redo_stuff(); return;}
    if(strncasecmp(name,"DEFAULT",7  )==0){
      set_default_params();
      continue;
    }

    if(strncasecmp(name,"!LOAD", 5 )==0){
      io_parameter_file(name,READEM);
      continue;
    }
    if(strncasecmp(name,"!SAVE", 5 )==0){
      io_parameter_file(name,WRITEM);
      continue;
    }
    
    else {
      index=find_user_name(PARAMBOX,name);
      if(index>=0){
	get_val(upar_names[index],&z);
	sprintf(value,"%s :",name);
	done=new_float(value,&z);
	if(done==0){
	  set_val(upar_names[index],z);
	  sprintf(junk,"%.16g",z);
	  set_edit_params(&ParamBox,index,junk);
	  draw_one_box(ParamBox,index);
	  reset_sliders();
	}
        if(done==-1){
         redo_stuff();
	  return;
	}
      }
    }
  }
}


void   redo_stuff()
    {
      evaluate_derived();
   re_evaluate_kernels();
	  redo_all_fun_tables();
        evaluate_derived();
  map_cobweb_refresh();
}
	

void   set_default_ics()
{
  int i;
  for(i=0;i<NODE+NMarkov;i++)
    last_ic[i]=default_ic[i];
   redraw_ics();
   map_cobweb_refresh();
}

  

void   set_default_params()
 {

 int i;
 char junk[256];
 for(i=0;i<NUPAR;i++){
   set_val(upar_names[i],default_val[i]);
   sprintf(junk,"%.16g",default_val[i]);
   set_edit_params(&ParamBox,i,junk);
 }
 
 redraw_params();
 re_evaluate_kernels();
 redo_all_fun_tables(); 
 map_cobweb_refresh();
 }
	

		
			

	
 

void draw_editable(win,string,off,cursor,mc) 
     Window win;
     char *string;
     int off,cursor,mc;
/* cursor position in letters to the left */
/* first character of string is off */
{
  
 int l=strlen(string)-off,rev,cp;
 Window focus;
 if(l>mc)l=mc;
 XClearWindow(display,win);
  XDrawString(display,win,small_gc,0,CURY_OFF,string+off,l);
 XGetInputFocus(display,&focus,&rev);
  if(focus==win){
    cp=DCURXs*(cursor-off); /* must be fixed */
    put_edit_cursor(win,cp);
} 
}     
 

void put_edit_cursor(w,pos)
     Window w;
     int pos;
{
  int x1=pos;
  int x2=x1+1;
  XDrawLine(display,w,small_gc,x1,1,x1,DCURYs-1);
  XDrawLine(display,w,small_gc,x2,1,x2,DCURYs-1);
}





int edit_bitem(b,i,ch)
     int i;
     BoxList *b;
     char ch;
{
  Window win=b->we[i];
  int i0=i+b->n0;
  char *string=b->value[i0];
  int off=b->off[i0];
  int pos=b->pos[i0];
  int mc=b->mc;
  int l=strlen(string),wpos=pos-off;

  
  switch(ch){
  case LEFT:
    if(pos>0){
      pos--;
      wpos--;
      if(wpos<0){
	off=off-4;
	if(off<0)off=0;
	wpos=pos-off;
      }
    }
    else
     ping();
    break;
  case RIGHT:
    if(pos<l){
      pos++;
      wpos++;
      if(wpos>mc){
	off=off+4;
	if(off+mc>l)
	  off=l-mc;
	wpos=pos-off;
      }
    }
    else
      ping();
    break;
  case HOME:
    pos=0;
    wpos=0;
    break;
  case END:
    pos=l;
    wpos=mc;
    break;
  case BADKEY:
    return 0;

  case DOWN: box_list_scroll(b,-1);
    return 0;
  case UP:
   box_list_scroll(b,1);
   return 0;
  case PGUP:
   box_list_scroll(b,b->nwin);
   return 0;
  case PGDN:
   box_list_scroll(b,-b->nwin);
    return 0;    /* junk key  */
  case ESC: 
    return EDIT_ESC;
  case FINE:
    return EDIT_NEXT;
  case BKSP:
    /*
    if(pos<l){
      memmov(&string[pos],&string[pos+1],l-pos);
      l--;
    }
    else
     ping();
     break; */
  case DEL:

    if(pos>0){
      memmov(&string[pos-1],&string[pos],l-pos+1);
      pos--;
      wpos--;
      if(wpos<0){
	off=off-4;
	if(off<0)off=0;
	wpos=pos-off;
      }
      l--;
    }
    else
      ping();
    break;
  case TAB: return EDIT_DONE;
  default:
    if( (ch>=' ') && (ch <= '~')){
      if(strlen(string)>=256)
	ping();
      else {
	movmem(&string[pos+1],&string[pos],l-pos+1);
	string[pos]=ch;
	pos=pos+1;
	wpos++;
	l++;
	if(wpos>mc){
	  off=off+4;
	  if(off+mc>l)
	    off=l-mc;
	  wpos=pos-off;
	}
      }
    }
    break;   
    }
/* all done lets save everything */
  off=pos-wpos;


  b->off[i0]=off;
  b->pos[i0]=pos;
  draw_editable(win,string,off,pos,mc);
  return 0;
}    


void add_edit_float(b,i,z)
     double z;
     int i;
     BoxList *b;
{
  char junk[256];
  sprintf(junk,"%.16g",z);
  add_editval(b,i,junk);
}


void set_edit_params(b,i,string)
BoxList *b;
     int i;
     char *string;
{
  int l=strlen(string);
  strcpy(b->value[i],string);
  b->off[i]=0;
  if(l>b->mc)
    b->pos[i]=b->mc;
  else
    b->pos[i]=l;
}


void add_editval(b,i,string)
     BoxList *b;
     int i;
     char *string;
{
  int n0=b->n0,n1=b->n0+b->nwin-1;
  int iw;
  set_edit_params(b,i,string);
  if(i<n0||i>n1)return;
  iw=i-n0;
  if(b->xuse)
    draw_editable(b->we[iw],string,b->off[i],b->pos[i],b->mc);
}
	

void check_box_cursor()
{
  int n0;
  if(HotBoxItem<0||HotBox->xuse==0)return;
  n0=HotBox->n0;
  draw_editable(HotBox->we[HotBoxItem],HotBox->value[HotBoxItem+n0],
		HotBox->off[HotBoxItem],HotBox->pos[HotBoxItem],
		HotBox->mc);
  HotBoxItem=-1;
}


void prt_focus()
{
  Window focus;
  int rev;
   XGetInputFocus(display,&focus,&rev);
   plintf(" focus=%d\n",focus);
}
	

int to_float(s,z)
     char *s;
     double *z;
{
  int flag;
  *z=0.0;
  if(s[0]=='%')
    {
      flag=do_calc(&s[1],z);
      if(flag==-1)return -1;
      return 0;
    }
  *z=atof(s);
  return(0);
}
  

void set_value_from_box(b,i)
     BoxList *b;
     int i;
{
  char *s;
  double z;
  s=b->value[i];
  switch(b->type){
  case ICBOX:
    if(to_float(s,&z)==-1)return;
    rec_set(uvar_names[i],last_ic[i],z);
    last_ic[i]=z;
    add_edit_float(b,i,z);
    break;
  case PARAMBOX:
    if(to_float(s,&z)==-1)return;
    {double zold=z;get_val(upar_names[i],&zold);rec_set(upar_names[i],zold,z);}
    set_val(upar_names[i],z);
    add_edit_float(b,i,z);
    break;
		    
  case BCBOX:
    strcpy(my_bc[i].string,s);
    add_editval(b,i,s);
    break;
  case DELAYBOX:
    strcpy(delay_string[i],s);
    add_editval(b,i,s);
    break;

  } 
}
 

void load_entire_box(b)
     BoxList *b;
{
  int i,n=b->n;

  for(i=0;i<n;i++)
    set_value_from_box(b,i);
  if(b->type==PARAMBOX){
    re_evaluate_kernels();
    redo_all_fun_tables();
    reset_sliders();
  }
  if(b->type==PARAMBOX||b->type==ICBOX)map_cobweb_refresh();
  if(b->type==DELAYBOX){
   do_init_delay(DELAY);
  }
}
 

















