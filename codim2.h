#ifndef _codim2_h_
#define _codim2_h_

/* Codimension-two points on two-parameter curves of equilibria:
     BT  Bogdanov-Takens      CP  cusp                 ZH  zero-Hopf (fold-Hopf)
     HH  double Hopf          GH  generalised Hopf (Bautin)
   They are found as sign changes of test functions between consecutive points of a
   fold (LP) or Hopf (HB) curve; see hopf_l1.c. */

#define C2_BT 0
#define C2_CP 1
#define C2_ZH 2
#define C2_HH 3
#define C2_GH 4
#define C2_NTYPES 5
/* rows of the table that are not found by the test functions: the end of a branch of periodic orbits */
#define C2_SNIC 5
#define C2_HOM 6
#define C2_NALL 7

#define C2_LP 0     /* a fold curve of equilibria  */
#define C2_HB 1     /* a Hopf curve of equilibria  */

#define C2_MAXEV 8

typedef struct {
  int type;           /* C2_BT ... */
  int kind;           /* the kind of curve it was found on: C2_LP or C2_HB */
  int curve;          /* which run of the continuation (a new one starts with each first point) */
  double frac;        /* how far from the previous point to this one (0..1) */
  double par[8];      /* AUTO's parameters at the point (interpolated)      */
  double *u;          /* the equilibrium there (NODE values); valid until the next call */
} C2EVENT;

extern char *c2_names[C2_NALL];

/* Feed the points of a curve in order.  first=1 for the first point of a curve.
   Returns the number of codim-2 points between the previous point and this one. */
int codim2_stream(int kind, int first, const double *par, const double *u,
                  int icp1, int icp2, C2EVENT *ev);
void codim2_stream_reset(void);
void codim2_eigs(const double *par, const double *u, char *out, int len);

/* the table and its window (codim2.c) */
void codim2_clear(void);
int  codim2_record(C2EVENT *ev, int icp1, int icp2, double tol1, double tol2);
void codim2_open(void);
void codim2_close(void);
int  codim2_nrows(void);
int  codim2_record_end(int type,int icp1,const double *par,const double *u,int n,double per,
                       int ibr,int lab,int nu,int ns,int rev,const char *note);

#endif
