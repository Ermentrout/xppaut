#ifndef _load_eqn_h_
#define _load_eqn_h_

#include <stdio.h>

/* parameter sliders: SLIDERS_PER_ROW across, up to MAX_SLIDER_ROWS rows */
#ifndef MAX_PAR_SLIDERS
#define SLIDERS_PER_ROW 3
#define MAX_SLIDER_ROWS 6
#define MAX_PAR_SLIDERS (SLIDERS_PER_ROW*MAX_SLIDER_ROWS)
#endif

/*
The acutual max filename length is determined by the 
FILENAME_MAX (see <stdio.h>), and usually 4096 -- but
this is huge and usually overkill.  On the otherhand 
the old Xpp default string buffer size of 100 is a bit
restricitive for lengths of filenames. You could also 
set this define in the Makefile or at compile time to 
override the below definition.
*/

#ifndef XPP_MAX_NAME
#define XPP_MAX_NAME 300
#if (XPP_MAX_NAME > FILENAME_MAX)
	#define XPP_MAX_NAME FILENAME_MAX
#endif
#endif



/*
Options are set according to an order of precedence.  Each option is
claimed by the first source that sets it, so from highest to lowest:

command line > ODE file (@ ...) > .xpprc > options file > built-in defaults

where the options file is default.opt or the file named by an "option"
line in the ODE file.  (Window creation options such as colors and fonts
must be known before the ODE file is read, so those are taken from the
command line and .xpprc only.)

Add any options here that you might want to track.
*/
typedef struct {
   int BIG_FONT_NAME;
   int SMALL_FONT_NAME;
   int BACKGROUND;
   int IXPLT;
   int IYPLT;
   int IZPLT;
   int AXES;
   int NMESH;
   int METHOD;
   int TIMEPLOT;
   int MAXSTOR;
   int TEND;
   int DT;
   int T0;
   int TRANS;
   int BOUND;
   int TOLER;
   int DELAY;
   int XLO;
   int XHI;
   int YLO;
   int YHI;  
   int UserBlack;
   int UserWhite;
   int UserMainWinColor;
   int UserDrawWinColor;
   int UserGradients;
   int UserBGBitmap;
   int UserMinWidth;
   int UserMinHeight;
   int YNullColor;
   int XNullColor;
   int StableManifoldColor;
   int UnstableManifoldColor;
   int START_LINE_TYPE;
   int RandSeed;
   int PaperWhite;
   int COLORMAP;
   int NPLOT;
   int DLL_LIB;
   int DLL_FUN;
   int XP;
   int YP;
   int ZP;
   int NOUT;
   int VMAXPTS;
   int TOR_PER;
   int JAC_EPS;
   int NEWT_TOL;
   int MFLEN;
   int MFINIT;
   int MFAMIN;
   int MFAMAX;
   int MFDAMIN;
   int MFDAMAX;
   int MFDMIN;
   int MFDMAX;
   int NEWT_ITER;
   int FOLD;
   int DTMIN;
   int DTMAX;
   int ATOL;
   int TOL;
   int BANDUP;
   int BANDLO;
   int PHI;
   int THETA;
   int XMIN;
   int XMAX;
   int YMIN;
   int YMAX;
   int ZMIN;
   int ZMAX;
   int POIVAR;
   int OUTPUT;
   int POISGN;  
   int POIEXT;
   int POISTOP;
   int STOCH;
   int POIPLN;
   int POIMAP;
   int RANGEOVER;
   int RANGESTEP;
   int RANGELOW;
   int RANGEHIGH;
   int RANGERESET;
   int RANGEOLDIC;
   int RANGE;
   int NTST;
   int NMAX;
   int NPR;
   int NCOL;
   int DSMIN;
   int DSMAX;
   int DS;
   int PARMAX;
   int NORMMIN;
   int NORMMAX;
   int EPSL;
   int EPSU;
   int EPSS;
   int RUNNOW;
   int SEC;
   int UEC;
   int SPC;
   int UPC;
   int AUTOEVAL;
   int AUTOXMAX;
   int AUTOYMAX;
   int AUTOXMIN;
   int AUTOYMIN;
   int AUTOVAR;
   int PS_FONT;
   int PS_LW;   
   int PS_FSIZE;
   int PS_COLOR;
   int FOREVER;
   int BVP_TOL;
   int BVP_EPS;
   int BVP_MAXIT;
   int BVP_FLAG;
   int SOS;
   int FFT;
   int HIST;
   int PltFmtFlag;
   int ATOLER;
   int MaxEulIter;
   int EulTol;
   int EVEC_ITER;
   int EVEC_ERR;
   int NULL_ERR;
   int NEWT_ERR;
   int NULL_HERE;
   int TUTORIAL;
   int SLIDEEQ;    /* @ SLIDEEQ=1   : sliders find equilibria + manifolds */
   int SLIDETRAJ;  /* @ SLIDETRAJ=1 : ...and also draw the trajectory     */
   int SLIDEALL;   /* @ SLIDEALL=1  : 2D flows: find ALL equilibria        */
   int SLIDESEP;   /* @ SLIDESEP=1  : ...and draw the separatrices too     */
   int SLIDESTR;   /* @ SLIDESTR=1  : ...and the strong stable manifolds   */
   int SLIDESUN;   /* @ SLIDESUN=1  : ...and the strong unstable manifolds */
   int SLIDERN[MAX_PAR_SLIDERS];     /* @ S1..Sn   : parameter/variable name */
   int SLIDERNLO[MAX_PAR_SLIDERS];   /* @ SLO1..   : low end                  */
   int SLIDERNHI[MAX_PAR_SLIDERS];   /* @ SHI1..   : high end                 */
  int POSTPROCESS;
  int HISTCOL;
  int HISTLO;
  int HISTHI;
  int HISTBINS;
  int SPECCOL;
  int SPECCOL2;
  int SPECWIDTH;
  int SPECWIN;
  int PLOTFORMAT;
  int DFGRID;
  int DFBATCH;
  int NCBATCH;
  int COLORVIA;
  int COLORIZE;
  int COLORLO;
  int COLORHI;
  int HISTCOL2;
  int HISTLO2;
  int HISTHI2;
  int HISTBINS2;



  } OptionsSet;


void dump_torus(FILE *fp, int f);
void load_eqn(void);
void set_X_vals(void);
void set_all_vals(void);
void read_defaults(FILE *fp);
void fil_flt(FILE *fpt, double *val);
void fil_int(FILE *fpt, int *val);
void add_intern_set(char *name, char *does);
void extract_action(char *ptr);
void extract_internset(int j);
void do_intern_set(char *name1, char *value);
int msc(char *s1, char *s2);
void set_internopts(OptionsSet *mask);
void set_internopts_xpprc_and_comline(void);
void split_apart(char *bob, char *name, char *value);
void check_for_xpprc(void);
void stor_internopts(char *s1);
void set_option(char *s1, char *s2,int force,OptionsSet *mask);



#endif
